//! Data-parallel loops: rayon natively, sequential on wasm (no threads in the browser build).
//! Each item is computed independently and results keep their order, so both give identical
//! results; only loops with no cross-item floating-point accumulation should use these.

/// `f` applied to each item, in order.
pub fn map<T: Sync, U: Send>(items: &[T], f: impl Fn(&T) -> U + Sync + Send) -> Vec<U> {
    #[cfg(not(target_arch = "wasm32"))]
    {
        use rayon::prelude::*;
        items.par_iter().map(f).collect()
    }
    #[cfg(target_arch = "wasm32")]
    {
        items.iter().map(f).collect()
    }
}

/// `f` applied to each index in `0..n`, in order.
pub fn map_indices<U: Send>(n: usize, f: impl Fn(usize) -> U + Sync + Send) -> Vec<U> {
    #[cfg(not(target_arch = "wasm32"))]
    {
        use rayon::prelude::*;
        (0..n).into_par_iter().map(f).collect()
    }
    #[cfg(target_arch = "wasm32")]
    {
        (0..n).map(f).collect()
    }
}

/// `f` applied to each item in place.
pub fn for_each_mut<T: Send>(items: &mut [T], f: impl Fn(&mut T) + Sync + Send) {
    #[cfg(not(target_arch = "wasm32"))]
    {
        use rayon::prelude::*;
        items.par_iter_mut().for_each(f);
    }
    #[cfg(target_arch = "wasm32")]
    {
        items.iter_mut().for_each(f);
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn results_keep_input_order() {
        let items: Vec<u64> = (0..10_000).collect();
        assert_eq!(super::map(&items, |&x| x * x), items.iter().map(|&x| x * x).collect::<Vec<_>>());
        assert_eq!(super::map_indices(5, |i| i + 1), vec![1, 2, 3, 4, 5]);
        let mut doubled = items.clone();
        super::for_each_mut(&mut doubled, |x| *x *= 2);
        assert!(doubled.iter().zip(&items).all(|(d, x)| *d == 2 * x));
    }
}
