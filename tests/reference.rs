//! The features against reference values (`tests/reference.json`): 30 generated series of
//! 100, 1,000 and 10,000 values, and edge cases. The reference values are masked.

use serde_json::Value;

/// Relative tolerance, with an absolute floor for values near zero.
const RELATIVE: f64 = 1e-9;
const ABSOLUTE: f64 = 1e-12;

fn number(v: &Value) -> f64 {
    match v {
        Value::Null => f64::NAN,
        Value::String(s) if s == "inf" => f64::INFINITY,
        Value::String(s) if s == "-inf" => f64::NEG_INFINITY,
        v => v.as_f64().expect("a number"),
    }
}

fn close(got: f64, want: f64) -> bool {
    if want.is_nan() || want.is_infinite() {
        return got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan());
    }
    (got - want).abs() <= RELATIVE * want.abs() + ABSOLUTE
}

#[test]
fn matches_reference_values() {
    let text = std::fs::read_to_string("tests/reference.json").expect("tests/reference.json");
    let reference: Value = serde_json::from_str(&text).expect("valid JSON");
    let names: Vec<&str> = reference["names"]
        .as_array()
        .expect("names")
        .iter()
        .map(|n| n.as_str().expect("a name"))
        .collect();
    assert_eq!(names, catch22::NAMES);

    let mut mismatches = Vec::new();
    for case in reference["cases"].as_array().expect("cases") {
        let name = case["name"].as_str().expect("a case name");
        let series: Vec<f64> = case["series"]
            .as_array()
            .expect("series")
            .iter()
            .map(number)
            .collect();
        let got = catch22::compute_masked(&series).as_array();
        for (i, name_i) in names.iter().enumerate() {
            let want = number(&case["values"][name_i]);
            if !close(got[i], want) {
                mismatches.push(format!("{name} {}: got {}, want {want}", names[i], got[i]));
            }
        }
    }
    assert!(
        mismatches.is_empty(),
        "{} mismatches:\n{}",
        mismatches.len(),
        mismatches.join("\n")
    );
}
