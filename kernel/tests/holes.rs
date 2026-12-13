use bzk::geom2::{Region, Rule, Seg, boolean};

fn disk(x: f64) -> Region {
    let a = [x, 7.];
    vec![vec![vec![Seg::Arc {
        a,
        b: a,
        c: [x, 5.],
        r: 2.,
        ccw: true,
    }]]]
}

#[test]
fn keep_separate_holes_exact_and_merge_overlapping_ones() {
    let points = [[0., 0.], [20., 0.], [20., 10.], [0., 10.]];
    let outer = (0..4)
        .map(|i| Seg::Line {
            a: points[i],
            b: points[(i + 1) % 4],
        })
        .collect();
    let mut a = vec![vec![outer]];
    for x in [5., 12.] {
        a = boolean(&a, &disk(x), Rule::Difference).unwrap();
        let start = [x, 7.];
        assert_eq!(
            a[0].last().unwrap(),
            &vec![Seg::Arc {
                a: start,
                b: start,
                c: [x, 5.],
                r: 2.,
                ccw: false
            }]
        );
    }
    let merged = boolean(&a, &disk(7.), Rule::Difference).unwrap();
    assert_eq!(merged[0].len(), 3);
    assert_eq!(
        boolean(&a, &disk(19.), Rule::Difference).unwrap()[0].len(),
        3
    );
}
