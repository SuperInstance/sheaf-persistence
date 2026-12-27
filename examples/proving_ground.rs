//! Proving ground: filtered hollow->filled triangle + a square cycle
//! filled later; Betti curves and barcodes, exact. Checksum for
//! Thor/ProArt comparison.
use sheaf_persistence::Sheaf;

fn fnv(s: &str) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for b in s.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

fn main() {
    let mut lines = String::new();
    // Square cycle: vertices stage0, edges stage1, two triangles stage3
    // (stage2 adds a diagonal, splitting the cycle class).
    let sheaf = Sheaf::constant(&[
        (vec![0], 0), (vec![1], 0), (vec![2], 0), (vec![3], 0),
        (vec![0, 1], 1), (vec![1, 2], 1), (vec![2, 3], 1), (vec![0, 3], 1),
        (vec![0, 2], 2),
        (vec![0, 1, 2], 3), (vec![0, 2, 3], 3),
    ])
    .unwrap();
    sheaf.verify_cochain_complex().unwrap();
    for k in 0..2 {
        lines += &format!("betti{k} curve {:?}\n", sheaf.betti_curve(k).unwrap());
        lines += &format!("barcode{k} {:?}\n", sheaf.barcode(k).unwrap());
    }
    print!("{lines}");
    println!("checksum {:016x}", fnv(&lines));
}
