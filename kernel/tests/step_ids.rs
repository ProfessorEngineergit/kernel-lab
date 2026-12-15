use bzk::step::parse;

#[test]
fn ambiguous_ids_never_select_a_different_entity() {
    for input in [
        "DATA;#1=A();#1=B();ENDSEC;",
        "DATA;#1=A();#2=B(#4294967297);ENDSEC;",
        "DATA;#1=A();#4294967297=B();ENDSEC;",
        "DATA;#=A();ENDSEC;",
        "DATA;#1=B(#);ENDSEC;",
    ] {
        assert!(parse(input.as_bytes()).is_err(), "{input}");
    }
}

#[test]
fn sparse_references_keep_numeric_order() {
    let file = parse(b"DATA;#5000000=A(#2);#2=B();#4000000=C(#5000000);ENDSEC;").unwrap();
    assert_eq!(file.ids().collect::<Vec<_>>(), [2, 4000000, 5000000]);
    assert!(file.get(3).is_none());
    let id = file.get(4000000).unwrap().args()[0].r().unwrap();
    assert_eq!(file.get(id).unwrap().name(), "A");
}

#[test]
fn sparse_ids_use_the_full_supported_range() {
    let file = parse(b"DATA;#4294967295=A(#256);#256=B(#255);#255=C();ENDSEC;").unwrap();
    assert_eq!(file.ids().collect::<Vec<_>>(), [255, 256, u32::MAX]);
    assert_eq!(file.get(u32::MAX).unwrap().args()[0].r(), Some(256));
    assert!(parse(b"DATA;#256=A();#256=B();ENDSEC;").is_err());
}

#[test]
fn names_with_the_same_length_and_initial_stay_distinct() {
    let file = parse(b"DATA;#1=AX(.AY.);#2=AY(.AX.);#3=AX(.AX.);ENDSEC;").unwrap();
    for (id, name, flag) in [(1, "AX", "AY"), (2, "AY", "AX"), (3, "AX", "AX")] {
        let entity = file.get(id).unwrap();
        assert_eq!(entity.name(), name);
        assert_eq!(entity.args()[0].en(), Some(flag));
    }
}

#[test]
fn records_keep_numeric_order_across_both_indexes() {
    let file =
        parse(b"DATA;#5000000=LAST();#7=SECOND();#1=FIRST();#4000000=THIRD();ENDSEC;").unwrap();
    let names = file.records().map(|e| e.name()).collect::<Vec<_>>();
    assert_eq!(names, ["FIRST", "SECOND", "THIRD", "LAST"]);
}
