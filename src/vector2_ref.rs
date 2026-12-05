#![allow(dead_code)]

/// A reference-based 2D vector implementation that holds mutable references to f64 values.
///
/// This structure provides mathematical operations on 2D vectors using mutable references
/// to external f64 values rather than owning the values directly.
pub struct Vector2Ref<'a> {
    /// Mutable reference to the x component
    pub x: &'a mut f64,
    /// Mutable reference to the y component
    pub y: &'a mut f64,
}

impl<'a> Vector2Ref<'a> {
    /// Creates a new Vector2Ref from mutable references to two f64 values.
    ///
    /// # Arguments
    ///
    /// * `x` - A mutable reference to the x component
    /// * `y` - A mutable reference to the y component
    ///
    /// # Examples
    ///
    /// ```
    /// use ginger::vector2_ref::Vector2Ref;
    ///
    /// let mut x_val = 1.0;
    /// let mut y_val = 2.0;
    ///
    /// let mut v = Vector2Ref::new(&mut x_val, &mut y_val);
    /// ```
    #[inline]
    pub fn new(x: &'a mut f64, y: &'a mut f64) -> Self {
        Vector2Ref { x, y }
    }

    /// Current value of the x component.
    #[inline]
    pub fn x(&self) -> f64 {
        *self.x
    }

    /// Current value of the y component.
    #[inline]
    pub fn y(&self) -> f64 {
        *self.y
    }

    /// Computes the dot product of this vector with another vector.
    ///
    /// $$\vec{a} \cdot \vec{b} = a_x b_x + a_y b_y$$
    ///
    /// # Arguments
    ///
    /// * `other` - Another Vector2Ref to compute the dot product with
    ///
    /// # Examples
    ///
    /// ```
    /// use ginger::vector2_ref::Vector2Ref;
    ///
    /// let mut x1 = 1.0;
    /// let mut y1 = 2.0;
    /// let mut x2 = 3.0;
    /// let mut y2 = 4.0;
    ///
    /// let v1 = Vector2Ref::new(&mut x1, &mut y1);
    /// let v2 = Vector2Ref::new(&mut x2, &mut y2);
    /// let result = v1.dot(&v2);
    ///
    /// assert_eq!(result, 11.0); // 1*3 + 2*4 = 11
    /// ```
    #[inline]
    pub fn dot(&self, other: &Vector2Ref) -> f64 {
        *self.x * *other.x + *self.y * *other.y
    }

    /// Computes the cross product of this vector with another vector.
    ///
    /// $$\vec{a} \times \vec{b} = a_x b_y - a_y b_x$$
    ///
    /// # Arguments
    ///
    /// * `other` - Another Vector2Ref to compute the cross product with
    ///
    /// # Examples
    ///
    /// ```
    /// use ginger::vector2_ref::Vector2Ref;
    ///
    /// let mut x1 = 1.0;
    /// let mut y1 = 2.0;
    /// let mut x2 = 3.0;
    /// let mut y2 = 4.0;
    ///
    /// let v1 = Vector2Ref::new(&mut x1, &mut y1);
    /// let v2 = Vector2Ref::new(&mut x2, &mut y2);
    /// let result = v1.cross(&v2);
    ///
    /// assert_eq!(result, -2.0); // 1*4 - 3*2 = -2
    /// ```
    #[inline]
    pub fn cross(&self, other: &Vector2Ref) -> f64 {
        *self.x * *other.y - *other.x * *self.y
    }

    /// Adds another vector to this vector in-place.
    ///
    /// $$\vec{a} \mathrel{+}= \vec{b} \implies (a_x + b_x,\; a_y + b_y)$$
    ///
    /// # Arguments
    ///
    /// * `other` - Another Vector2Ref to add to this vector
    ///
    /// # Examples
    ///
    /// ```
    /// use ginger::vector2_ref::Vector2Ref;
    ///
    /// let mut x1 = 1.0;
    /// let mut y1 = 2.0;
    /// let mut x2 = 3.0;
    /// let mut y2 = 4.0;
    ///
    /// let mut v1 = Vector2Ref::new(&mut x1, &mut y1);
    /// let v2 = Vector2Ref::new(&mut x2, &mut y2);
    /// v1.add_assign(&v2);
    ///
    /// assert_eq!(*v1.x, 4.0); // 1 + 3 = 4
    /// assert_eq!(*v1.y, 6.0); // 2 + 4 = 6
    /// ```
    pub fn add_assign(&mut self, other: &Vector2Ref) {
        *self.x += *other.x;
        *self.y += *other.y;
    }

    /// Subtracts another vector from this vector in-place.
    ///
    /// $$\vec{a} \mathrel{-}= \vec{b} \implies (a_x - b_x,\; a_y - b_y)$$
    ///
    /// # Arguments
    ///
    /// * `other` - Another Vector2Ref to subtract from this vector
    ///
    /// # Examples
    ///
    /// ```
    /// use ginger::vector2_ref::Vector2Ref;
    ///
    /// let mut x1 = 5.0;
    /// let mut y1 = 6.0;
    /// let mut x2 = 3.0;
    /// let mut y2 = 4.0;
    ///
    /// let mut v1 = Vector2Ref::new(&mut x1, &mut y1);
    /// let v2 = Vector2Ref::new(&mut x2, &mut y2);
    /// v1.sub_assign(&v2);
    ///
    /// assert_eq!(*v1.x, 2.0); // 5 - 3 = 2
    /// assert_eq!(*v1.y, 2.0); // 6 - 4 = 2
    /// ```
    pub fn sub_assign(&mut self, other: &Vector2Ref) {
        *self.x -= *other.x;
        *self.y -= *other.y;
    }

    /// Scales this vector by a scalar value in-place.
    ///
    /// $$\vec{v} \mathrel{*}= \alpha \implies (v_x \cdot \alpha,\; v_y \cdot \alpha)$$
    ///
    /// # Arguments
    ///
    /// * `alpha` - The scalar value to multiply the vector by
    ///
    /// # Examples
    ///
    /// ```
    /// use ginger::vector2_ref::Vector2Ref;
    ///
    /// let mut x = 2.0;
    /// let mut y = 3.0;
    ///
    /// let mut v = Vector2Ref::new(&mut x, &mut y);
    /// v.mul_assign(2.0);
    ///
    /// assert_eq!(*v.x, 4.0); // 2 * 2 = 4
    /// assert_eq!(*v.y, 6.0); // 3 * 2 = 6
    /// ```
    pub fn mul_assign(&mut self, alpha: f64) {
        *self.x *= alpha;
        *self.y *= alpha;
    }

    /// Divides this vector by a scalar value in-place.
    ///
    /// $$\vec{v} \mathrel{/}= \alpha \implies (v_x / \alpha,\; v_y / \alpha)$$
    ///
    /// # Arguments
    ///
    /// * `alpha` - The scalar value to divide the vector by
    ///
    /// # Examples
    ///
    /// ```
    /// use ginger::vector2_ref::Vector2Ref;
    ///
    /// let mut x = 6.0;
    /// let mut y = 8.0;
    ///
    /// let mut v = Vector2Ref::new(&mut x, &mut y);
    /// v.div_assign(2.0);
    ///
    /// assert_eq!(*v.x, 3.0); // 6 / 2 = 3
    /// assert_eq!(*v.y, 4.0); // 8 / 2 = 4
    /// ```
    pub fn div_assign(&mut self, alpha: f64) {
        *self.x /= alpha;
        *self.y /= alpha;
    }
}

impl std::fmt::Display for Vector2Ref<'_> {
    /// Formats the vector as `{x, y}`, matching the C++ `operator<<`.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{{{}, {}}}", self.x(), self.y())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_vector2() {
        let mut x = 1.0;
        let mut y = 2.0;

        let mut v = Vector2Ref::new(&mut x, &mut y);
        v.mul_assign(2.0);
        assert_eq!(*v.x, 2.0);
        assert_eq!(*v.y, 4.0);

        let mut v2 = Vector2Ref::new(&mut x, &mut y);
        v2.mul_assign(2.0);
        assert_eq!(*v2.y, 8.0);
    }

    #[test]
    fn test_dot() {
        let mut x1 = 3.0;
        let mut y1 = 4.0;
        let mut x2 = 5.0;
        let mut y2 = 6.0;

        let v1 = Vector2Ref::new(&mut x1, &mut y1);
        let v2 = Vector2Ref::new(&mut x2, &mut y2);
        assert_eq!(v1.dot(&v2), 39.0);
    }

    #[test]
    fn test_cross() {
        let mut x1 = 3.0;
        let mut y1 = 4.0;
        let mut x2 = 5.0;
        let mut y2 = 6.0;

        let v1 = Vector2Ref::new(&mut x1, &mut y1);
        let v2 = Vector2Ref::new(&mut x2, &mut y2);
        assert_eq!(v1.cross(&v2), -2.0);
    }

    #[test]
    fn test_add_assign() {
        let mut x1 = 1.0;
        let mut y1 = 2.0;
        let mut x2 = 3.0;
        let mut y2 = 4.0;

        let mut v1 = Vector2Ref::new(&mut x1, &mut y1);
        let v2 = Vector2Ref::new(&mut x2, &mut y2);
        v1.add_assign(&v2);
        assert_eq!(*v1.x, 4.0);
        assert_eq!(*v1.y, 6.0);
    }

    #[test]
    fn test_sub_assign() {
        let mut x1 = 5.0;
        let mut y1 = 6.0;
        let mut x2 = 3.0;
        let mut y2 = 4.0;

        let mut v1 = Vector2Ref::new(&mut x1, &mut y1);
        let v2 = Vector2Ref::new(&mut x2, &mut y2);
        v1.sub_assign(&v2);
        assert_eq!(*v1.x, 2.0);
        assert_eq!(*v1.y, 2.0);
    }

    #[test]
    fn test_div_assign() {
        let mut x = 6.0;
        let mut y = 8.0;

        let mut v = Vector2Ref::new(&mut x, &mut y);
        v.div_assign(2.0);
        assert_eq!(*v.x, 3.0);
        assert_eq!(*v.y, 4.0);
    }
}
