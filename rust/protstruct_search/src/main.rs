use std::collections::HashSet;
use std::env;
use std::fs;
use rayon::prelude::*;

#[derive(Clone)]
struct Candidate {
    id: String,
    ss: String,
    sequence: String,
}

fn kmer_set(sequence: &str, k: usize) -> HashSet<&str> {
    (0..=sequence.len().saturating_sub(k))
        .map(|index| &sequence[index..index + k])
        .collect()
}

fn jaccard(first: &HashSet<&str>, second: &HashSet<&str>) -> f64 {
    if first.is_empty() || second.is_empty() {
        return 0.0;
    }
    let intersection = first.intersection(second).count();
    let union = first.union(second).count();
    intersection as f64 / union as f64
}

fn smith_waterman(query: &str, target: &str) -> (i32, usize, usize) {
    let rows = query.len();
    let cols = target.len();
    if rows == 0 || cols == 0 {
        return (0, 0, 0);
    }
    let mut matrix = vec![vec![0i32; cols + 1]; rows + 1];
    let mut best = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;
    for i in 1..=rows {
        for j in 1..=cols {
            let score = if query.as_bytes()[i - 1] == target.as_bytes()[j - 1] { 2 } else { -1 };
            let value = (0i32)
                .max(matrix[i - 1][j - 1] + score)
                .max(matrix[i - 1][j] - 2)
                .max(matrix[i][j - 1] - 2);
            matrix[i][j] = value;
            if value > best {
                best = value;
                best_i = i;
                best_j = j;
            }
        }
    }
    let mut i = best_i;
    let mut j = best_j;
    let mut matches = 0usize;
    let mut aligned = 0usize;
    while i > 0 && j > 0 && matrix[i][j] > 0 {
        let current = matrix[i][j];
        let diagonal = matrix[i - 1][j - 1] + if query.as_bytes()[i - 1] == target.as_bytes()[j - 1] { 2 } else { -1 };
        if current == diagonal {
            aligned += 1;
            if query.as_bytes()[i - 1] == target.as_bytes()[j - 1] {
                matches += 1;
            }
            i -= 1;
            j -= 1;
        } else if current == matrix[i - 1][j] - 2 {
            aligned += 1;
            i -= 1;
        } else if current == matrix[i][j - 1] - 2 {
            aligned += 1;
            j -= 1;
        } else {
            break;
        }
    }
    (best, matches, aligned)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let input = args.windows(2).find(|pair| pair[0] == "--input").map(|pair| pair[1].as_str());
    let top = args.windows(2).find(|pair| pair[0] == "--top").and_then(|pair| pair[1].parse::<usize>().ok()).unwrap_or(20);
    let Some(input) = input else {
        eprintln!("usage: protstruct-search --input FILE --top N");
        std::process::exit(2);
    };
    let text = fs::read_to_string(input).expect("read input");
    let mut lines = text.lines();
    let query = lines.next().unwrap_or("__QUERY__\t\t");
    let fields: Vec<&str> = query.split('\t').collect();
    if fields.len() < 3 {
        eprintln!("invalid query row");
        std::process::exit(2);
    }
    let query_ss = fields[1];
    let query_sequence = fields[2];
    let query_kmers = kmer_set(query_sequence, 3);
    let candidates: Vec<Candidate> = lines.filter(|line| !line.is_empty()).map(|line| {
        let fields: Vec<&str> = line.split('\t').collect();
        Candidate { id: fields[0].to_string(), ss: fields[1].to_string(), sequence: fields[2].to_string() }
    }).collect();
    let mut results: Vec<(String, i32, usize, usize, f64)> = candidates.par_iter().map(|candidate| {
        let (score, matches, aligned) = smith_waterman(query_ss, &candidate.ss);
        let similarity = jaccard(&query_kmers, &kmer_set(&candidate.sequence, 3));
        (candidate.id.clone(), score, matches, aligned, similarity)
    }).collect();
    results.sort_by(|left, right| {
        let left_total = left.1 as f64 + 2.0 * left.4;
        let right_total = right.1 as f64 + 2.0 * right.4;
        right_total.partial_cmp(&left_total).unwrap_or(std::cmp::Ordering::Equal)
    });
    for (id, score, matches, aligned, similarity) in results.into_iter().take(top) {
        println!("{}\t{}\t{}\t{}\t{:.12}", id, score, matches, aligned, similarity);
    }
}
