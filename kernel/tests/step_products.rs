use bzk::{
    gmass::volume,
    gprim::{box_brep, merge},
    stepin,
    stepout::{StepPart, export_parts},
};

#[test]
fn product_names_and_colours_follow_their_solids() {
    let block = |x| {
        box_brep(
            [x, 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [2., 3., 5.],
        )
    };
    let pair = merge(&block(0.), &block(8.));
    let parts = [
        StepPart {
            name: "Bügel; Bob's #3".into(),
            colour: Some([0, 255, 0]),
        },
        StepPart {
            name: "R\\2".into(),
            colour: None,
        },
    ];
    assert!(export_parts(&pair, &parts[..1]).is_err());
    let file = export_parts(&pair, &parts).unwrap();
    assert!(file.is_ascii());
    assert!(file.contains(r"B\X2\00FC\X0\gel; Bob''s #3"));
    assert!(file.contains(r"R\\2"));
    assert_eq!(file.matches("=PRODUCT(").count(), 2);
    assert_eq!(file.matches("=STYLED_ITEM(").count(), 1);
    let (body, ids) = stepin::import_with_sources(file.as_bytes()).unwrap();
    assert_eq!(ids.len(), 2);
    assert!(
        file.lines().any(
            |line| line.contains("=STYLED_ITEM(") && line.ends_with(&format!(",#{});", ids[0]))
        )
    );
    assert!((volume(&body).unwrap() - 60.).abs() < 1e-8);
}
