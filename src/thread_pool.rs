//! Minimal fixed-size thread pool.
//!
//! Mirrors `ginger/thread_pool.hpp` in ginger-cpp. Tasks are submitted with
//! [`ThreadPool::enqueue`], which returns a [`std::sync::mpsc::Receiver`] used
//! as the Rust join handle. The pool owns its worker threads; dropping it
//! closes the queue and joins every worker.
//!
//! The root-finding solvers themselves use Rayon (the idiomatic Rust data
//! parallel API), but this pool is provided for API parity and for callers that
//! need a standalone executor.
//!
//! # Examples
//!
//! ```
//! use ginger::thread_pool::ThreadPool;
//!
//! let pool = ThreadPool::new(2);
//! let rx = pool.enqueue(|| 42).unwrap();
//! assert_eq!(rx.recv().unwrap(), 42);
//! ```

use std::fmt;
use std::sync::mpsc::{self, Receiver, Sender};
use std::sync::{Arc, Mutex, OnceLock};
use std::thread::{self, JoinHandle};

type Job = Box<dyn FnOnce() + Send + 'static>;

/// Error returned when a task cannot be enqueued (the pool has stopped).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EnqueueError;

impl fmt::Display for EnqueueError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("enqueue on a stopped thread pool")
    }
}

impl std::error::Error for EnqueueError {}

/// A fixed-size pool of worker threads.
pub struct ThreadPool {
    workers: Vec<JoinHandle<()>>,
    sender: Mutex<Option<Sender<Job>>>,
    size: usize,
}

impl ThreadPool {
    /// Create a pool with `num_threads` workers (at least one).
    pub fn new(num_threads: usize) -> Self {
        let size = num_threads.max(1);
        let (sender, receiver) = mpsc::channel::<Job>();
        let receiver = Arc::new(Mutex::new(receiver));

        let workers = (0..size)
            .map(|_| {
                let receiver = Arc::clone(&receiver);
                thread::spawn(move || worker_loop(&receiver))
            })
            .collect();

        ThreadPool {
            workers,
            sender: Mutex::new(Some(sender)),
            size,
        }
    }

    /// Number of worker threads in the pool.
    #[inline]
    pub fn size(&self) -> usize {
        self.size
    }

    /// Submit `task` and return a receiver for its result.
    ///
    /// Returns [`EnqueueError`] if the pool has already been shut down.
    pub fn enqueue<F, R>(&self, task: F) -> Result<Receiver<R>, EnqueueError>
    where
        F: FnOnce() -> R + Send + 'static,
        R: Send + 'static,
    {
        let (result_sender, result_receiver) = mpsc::channel();
        let job: Job = Box::new(move || {
            let _ = result_sender.send(task());
        });

        let sender = self.sender.lock().map_err(|_| EnqueueError)?;
        match sender.as_ref() {
            Some(sender) => sender.send(job).map_err(|_| EnqueueError)?,
            None => return Err(EnqueueError),
        }
        Ok(result_receiver)
    }
}

impl Drop for ThreadPool {
    fn drop(&mut self) {
        // Closing the queue makes every worker's `recv` fail and exit.
        if let Ok(mut sender) = self.sender.lock() {
            sender.take();
        }
        for worker in self.workers.drain(..) {
            let _ = worker.join();
        }
    }
}

fn worker_loop(receiver: &Arc<Mutex<Receiver<Job>>>) {
    loop {
        let job = {
            let guard = match receiver.lock() {
                Ok(guard) => guard,
                Err(_) => return,
            };
            guard.recv()
        };
        match job {
            Ok(job) => job(),
            Err(_) => return,
        }
    }
}

/// Shared thread pool sized to the machine's hardware concurrency.
///
/// Mirrors `ginger::get_thread_pool()` in ginger-cpp. The pool is created on
/// first use and lives for the remainder of the process.
pub fn get_thread_pool() -> &'static ThreadPool {
    static POOL: OnceLock<ThreadPool> = OnceLock::new();
    POOL.get_or_init(|| ThreadPool::new(thread::available_parallelism().map_or(1, |n| n.get())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::mpsc;

    #[test]
    fn test_thread_pool_runs_all_tasks() {
        let pool = ThreadPool::new(3);
        assert_eq!(pool.size(), 3);

        let (tx, rx) = mpsc::channel();
        for i in 0..16u32 {
            let tx = tx.clone();
            pool.enqueue(move || {
                tx.send(i).unwrap();
            })
            .unwrap();
        }
        drop(tx);

        let mut seen: Vec<u32> = rx.iter().collect();
        seen.sort_unstable();
        assert_eq!(seen, (0..16).collect::<Vec<_>>());
    }

    #[test]
    fn test_thread_pool_returns_values() {
        let pool = ThreadPool::new(2);
        let rx = pool.enqueue(|| 42).unwrap();
        assert_eq!(rx.recv().unwrap(), 42);
    }

    #[test]
    fn test_thread_pool_zero_threads_means_one() {
        let pool = ThreadPool::new(0);
        assert_eq!(pool.size(), 1);
    }

    #[test]
    fn test_get_thread_pool() {
        let pool = get_thread_pool();
        assert!(pool.size() >= 1);
        let rx = pool.enqueue(|| "done").unwrap();
        assert_eq!(rx.recv().unwrap(), "done");
    }
}
