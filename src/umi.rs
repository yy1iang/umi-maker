use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use std::sync::Arc;

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

pub struct UmiGenerator {
    length: usize,
    panel: Option<Arc<Vec<Vec<u8>>>>,
    base_seed: u64,
}

impl UmiGenerator {
    pub fn new(length: usize, num_umis: Option<usize>, seed: u64) -> Self {
        let panel = num_umis.map(|n| Arc::new(generate_panel(length, n, seed)));
        Self {
            length,
            panel,
            base_seed: seed,
        }
    }

    pub fn generate(&self, record_index: usize) -> Vec<u8> {
        let record_seed = self.base_seed.wrapping_add(record_index as u64);
        let mut rng = StdRng::seed_from_u64(record_seed);

        if let Some(panel) = &self.panel {
            let idx = rng.gen_range(0..panel.len());
            panel[idx].clone()
        } else {
            (0..self.length)
                .map(|_| BASES[rng.gen_range(0..4)])
                .collect()
        }
    }
}

fn generate_panel(length: usize, num_umis: usize, seed: u64) -> Vec<Vec<u8>> {
    let max_possible = 4usize.pow(length as u32);
    let actual_num = num_umis.min(max_possible);
    let mut rng = StdRng::seed_from_u64(seed);

    if actual_num > max_possible * 9 / 10 {
        let mut all_umis: Vec<Vec<u8>> = generate_all_umis(length);
        all_umis.shuffle(&mut rng);
        all_umis.truncate(actual_num);
        all_umis
    } else {
        use std::collections::HashSet;
        let mut umis = HashSet::with_capacity(actual_num);
        let max_attempts = actual_num * 10;
        let mut attempts = 0;

        while umis.len() < actual_num && attempts < max_attempts {
            let umi: Vec<u8> = (0..length).map(|_| BASES[rng.gen_range(0..4)]).collect();
            umis.insert(umi);
            attempts += 1;
        }

        let mut result: Vec<Vec<u8>> = umis.into_iter().collect();
        result.sort();
        result
    }
}

fn generate_all_umis(length: usize) -> Vec<Vec<u8>> {
    let total = 4usize.pow(length as u32);
    let mut result = Vec::with_capacity(total);

    for i in 0..total {
        let mut umi = vec![0u8; length];
        let mut n = i;
        for j in (0..length).rev() {
            umi[j] = BASES[n % 4];
            n /= 4;
        }
        result.push(umi);
    }

    result
}

pub fn generate_quality_string(length: usize) -> Vec<u8> {
    vec![b'J'; length]
}
