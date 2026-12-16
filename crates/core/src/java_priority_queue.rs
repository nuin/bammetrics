//! `java.util.PriorityQueue`: a binary heap whose `offer` sifts up and
//! whose `poll` moves the last item to the root and sifts it down, with
//! Java's tests at each step (`siftUpUsingComparator`,
//! `siftDownUsingComparator`). Items that compare equal come out in the
//! order the heap leaves them, which is neither the order offered nor its
//! reverse: htsjdk's `MergingIterator` hands out records at one place from
//! several inputs in this order. The comparator is passed to each call, so
//! the items may be indexes into the caller's own table.

use std::cmp::Ordering;

/// The heap. Each call takes the comparator; give every call the same one.
#[derive(Clone, Debug)]
pub struct PriorityQueue<T> {
    queue: Vec<T>,
}

impl<T> Default for PriorityQueue<T> {
    fn default() -> Self {
        Self { queue: Vec::new() }
    }
}

impl<T> PriorityQueue<T> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn len(&self) -> usize {
        self.queue.len()
    }

    pub fn is_empty(&self) -> bool {
        self.queue.is_empty()
    }

    /// The root, the item [`PriorityQueue::poll`] takes next.
    pub fn peek(&self) -> Option<&T> {
        self.queue.first()
    }

    /// `offer`: the item goes last, then moves up while it is less than
    /// its parent.
    pub fn offer(&mut self, item: T, cmp: &mut impl FnMut(&T, &T) -> Ordering) {
        let mut k = self.queue.len();
        self.queue.push(item);
        while k > 0 {
            let parent = (k - 1) >> 1;
            if cmp(&self.queue[k], &self.queue[parent]) != Ordering::Less {
                break;
            }
            self.queue.swap(k, parent);
            k = parent;
        }
    }

    /// `poll`: the root out, the last item in its place, then down while it
    /// is greater than the lesser child (the right child only when the left
    /// is greater than it).
    pub fn poll(&mut self, cmp: &mut impl FnMut(&T, &T) -> Ordering) -> Option<T> {
        if self.queue.is_empty() {
            return None;
        }
        let result = self.queue.swap_remove(0);
        let n = self.queue.len();
        let half = n >> 1;
        let mut k = 0;
        while k < half {
            let mut child = 2 * k + 1;
            let right = child + 1;
            if right < n && cmp(&self.queue[child], &self.queue[right]) == Ordering::Greater {
                child = right;
            }
            if cmp(&self.queue[k], &self.queue[child]) != Ordering::Greater {
                break;
            }
            self.queue.swap(k, child);
            k = child;
        }
        Some(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Java 21's `PriorityQueue` with a comparator on the key alone: offer
    /// ten (key, id) pairs, poll three, offer three more, poll the rest.
    /// The ids came out of the JVM in this order.
    #[test]
    fn priority_queue_equals_java_heap_order() {
        let keys = [2, 1, 2, 0, 1, 2, 0, 1, 1, 0];
        let more = [1, 0, 2];
        let mut cmp = |a: &(i32, usize), b: &(i32, usize)| a.0.cmp(&b.0);
        let mut queue = PriorityQueue::new();
        for (id, key) in keys.iter().enumerate() {
            queue.offer((*key, id), &mut cmp);
        }
        let mut out = Vec::new();
        for _ in 0..3 {
            out.push(queue.poll(&mut cmp).expect("an item").1);
        }
        for (at, key) in more.iter().enumerate() {
            queue.offer((*key, 10 + at), &mut cmp);
        }
        while let Some((_, id)) = queue.poll(&mut cmp) {
            out.push(id);
        }
        assert_eq!(out, [3, 9, 6, 11, 4, 7, 10, 1, 8, 0, 12, 5, 2]);
        assert!(queue.is_empty());
        assert!(queue.poll(&mut cmp).is_none());
    }
}
