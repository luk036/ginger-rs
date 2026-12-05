//! Robin Hood cycle iteration data structure.
//!
//! Mirrors `ginger/robin.hpp` (namespace `fun`) in ginger-cpp. A [`Robin`]
//! stores a circular sequence and lets callers iterate over every element
//! *except* one, starting at the element after the excluded one. This is the
//! ordering used by the atomic decoupled policy to spread concurrent reads
//! across slots.

/// Circular sequence supporting iteration that excludes one element.
///
/// # Examples
///
/// ```
/// use ginger::robin::Robin;
///
/// let robin = Robin::new(4);
/// let seen: Vec<_> = robin.exclude(2).collect();
/// assert_eq!(seen, vec![3, 0, 1]);
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Robin<T> {
    cycle: Vec<T>,
}

/// Iterator returned by [`Robin::exclude`].
pub struct RobinExclude<'a, T> {
    cycle: &'a [T],
    start: usize,
    yielded: usize,
    total: usize,
}

impl<T> Robin<T> {
    /// Build a Robin cycle from an explicit sequence of items.
    pub fn from_items(cycle: Vec<T>) -> Self {
        Robin { cycle }
    }

    /// Number of elements in the cycle.
    #[inline]
    pub fn len(&self) -> usize {
        self.cycle.len()
    }

    /// Whether the cycle is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.cycle.is_empty()
    }

    /// The underlying cycle, in storage order.
    #[inline]
    pub fn as_slice(&self) -> &[T] {
        &self.cycle
    }
}

impl Robin<usize> {
    /// Create a cycle containing the indices `0..num_parts`.
    ///
    /// Matches `fun::Robin<std::size_t>(num_parts)` in ginger-cpp.
    pub fn new(num_parts: usize) -> Self {
        Robin {
            cycle: (0..num_parts).collect(),
        }
    }
}

impl<T: Copy> Robin<T> {
    /// Iterate over every element except the one at `from_part`, starting with
    /// the element that follows it and wrapping around.
    ///
    /// The excluded position is treated modulo the cycle length; an empty cycle
    /// yields no elements.
    pub fn exclude(&self, from_part: usize) -> RobinExclude<'_, T> {
        let n = self.cycle.len();
        let start = if n == 0 { 0 } else { (from_part + 1) % n };
        RobinExclude {
            cycle: &self.cycle,
            start,
            yielded: 0,
            total: n.saturating_sub(1),
        }
    }

    /// Iterate over every element in storage order (no exclusion).
    pub fn iter(&self) -> std::slice::Iter<'_, T> {
        self.cycle.iter()
    }
}

impl<T: Copy> Iterator for RobinExclude<'_, T> {
    type Item = T;

    fn next(&mut self) -> Option<Self::Item> {
        if self.yielded == self.total || self.cycle.is_empty() {
            return None;
        }
        let idx = (self.start + self.yielded) % self.cycle.len();
        self.yielded += 1;
        Some(self.cycle[idx])
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.total - self.yielded;
        (remaining, Some(remaining))
    }
}

impl<T: Copy> ExactSizeIterator for RobinExclude<'_, T> {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_robin_exclude_order() {
        let robin = Robin::new(4);
        assert_eq!(robin.exclude(2).collect::<Vec<_>>(), vec![3, 0, 1]);
    }

    #[test]
    fn test_robin_exclude_each_position() {
        let robin = Robin::new(5);
        for skip in 0..5 {
            let seen: Vec<_> = robin.exclude(skip).collect();
            assert_eq!(seen.len(), 4);
            assert!(!seen.contains(&skip));
            let mut sorted = seen.clone();
            sorted.sort_unstable();
            let mut expected: Vec<_> = (0..5).filter(|&i| i != skip).collect();
            expected.sort_unstable();
            assert_eq!(sorted, expected);
        }
    }

    #[test]
    fn test_robin_empty() {
        let robin = Robin::<usize>::new(0);
        assert!(robin.is_empty());
        assert_eq!(robin.exclude(0).count(), 0);
    }

    #[test]
    fn test_robin_from_items() {
        let robin = Robin::from_items(vec![10, 20, 30]);
        assert_eq!(robin.exclude(0).collect::<Vec<_>>(), vec![20, 30]);
        assert_eq!(robin.iter().copied().collect::<Vec<_>>(), vec![10, 20, 30]);
    }
}
