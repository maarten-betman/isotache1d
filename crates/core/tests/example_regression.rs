//! Regression guard on the example cross-section.
//!
//! These numbers are not a verification against theory; they pin the current
//! behaviour so that later work packages cannot change results unnoticed. A
//! work package that changes them on purpose updates them in the same commit
//! and says why.

use isotache1d::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};

#[test]
fn example_settlement_at_10000_days() {
    let expected = [(0.0, 2.845), (-10.0, 2.087), (10.0, 2.232)];
    let xs: Vec<f64> = expected.iter().map(|e| e.0).collect();

    let res = example_section().run(
        &xs,
        &[10_000.0],
        EXAMPLE_DT0,
        EXAMPLE_GROWTH,
        EXAMPLE_DT_MAX,
    ).unwrap();

    for (ix, (x, want)) in expected.iter().enumerate() {
        let got = res.settlement[ix][0];
        assert!(
            (got - want).abs() < 1e-3,
            "x = {x} m: settlement {got:.4} m, expected {want:.3} m"
        );
    }
}
