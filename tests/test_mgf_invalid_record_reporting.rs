//! Integration tests for [`MGFIter::reporting_invalid_records`].

use mascot_rs::prelude::*;

type Item = Result<MascotGenericFormat>;

fn reporting(document: &str) -> impl Iterator<Item = Item> + '_ {
    MGFIter::<f64, _>::from_document(document).reporting_invalid_records()
}

fn headers(pairs: &[(&str, &str)]) -> Vec<(String, String)> {
    pairs
        .iter()
        .map(|(key, value)| ((*key).to_string(), (*value).to_string()))
        .collect()
}

fn is_record_with_spectrum_id(item: Option<&Item>, spectrum_id: &str) -> bool {
    matches!(
        item,
        Some(Ok(record))
            if record.metadata().arbitrary_metadata_value("SPECTRUMID") == Some(spectrum_id)
    )
}

#[test]
fn rejected_block_is_reported_and_iteration_continues() {
    let document = "BEGIN IONS\n\
SPECTRUMID=first\n\
PEPMASS=100\n\
CHARGE=oops\n\
100 1\n\
END IONS\n\
BEGIN IONS\n\
SPECTRUMID=second\n\
PEPMASS=100\n\
100 1\n\
END IONS\n";
    let mut records = reporting(document);

    let first = records.next();
    assert!(
        matches!(
            &first,
            Some(Err(MascotError::InvalidRecord { begin_line_number: 1, headers: reported, source }))
                if *reported == headers(&[
                    ("SPECTRUMID", "first"),
                    ("PEPMASS", "100"),
                    ("CHARGE", "oops"),
                ]) && matches!(
                    source.as_ref(),
                    MascotError::InputLine { line_number: 4, line, source }
                        if line == "CHARGE=oops"
                            && matches!(source.as_ref(), MascotError::InvalidCharge { .. })
                )
        ),
        "unexpected first item: {first:?}"
    );

    let second = records.next();
    assert!(
        is_record_with_spectrum_id(second.as_ref(), "second"),
        "unexpected second item: {second:?}"
    );
    assert!(records.next().is_none());
}

#[test]
fn headers_after_the_offending_line_are_reported() {
    let document = "BEGIN IONS\n\
PEPMASS=100\n\
CHARGE=oops\n\
SPECTRUMID=late\n\
100 1\n\
END IONS\n";

    let items: Vec<Item> = reporting(document).collect();

    assert!(
        matches!(
            items.as_slice(),
            [Err(MascotError::InvalidRecord { headers: reported, .. })]
                if *reported == headers(&[
                    ("PEPMASS", "100"),
                    ("CHARGE", "oops"),
                    ("SPECTRUMID", "late"),
                ])
        ),
        "unexpected items: {items:?}"
    );
}

#[test]
fn reported_cause_is_the_error_strict_iteration_returns() {
    let documents = [
        // Two invalid headers, of which only the first is the cause.
        "BEGIN IONS\nPEPMASS=100\nCHARGE=oops\nMSLEVEL=oops\n100 1\nEND IONS\n",
        // An invalid peak line.
        "BEGIN IONS\nPEPMASS=100\n100 oops\nEND IONS\n",
        // A block that only fails once it is complete, for lack of PEPMASS.
        "BEGIN IONS\nSPECTRUMID=incomplete\n100 1\nEND IONS\n",
        // A block that a new block cuts short.
        "BEGIN IONS\nPEPMASS=100\n100 1\nBEGIN IONS\nPEPMASS=100\n100 1\nEND IONS\n",
        // A block still open at the end of the input.
        "\nBEGIN IONS\nPEPMASS=100\n100 1\n",
    ];

    for document in documents {
        let strict = MGFIter::<f64, _>::from_document(document).next();
        let reported = reporting(document).next();

        assert!(
            matches!(
                (&strict, &reported),
                (Some(Err(strict)), Some(Err(MascotError::InvalidRecord { source, .. })))
                    if format!("{strict:?}") == format!("{source:?}")
            ),
            "strict iteration returned {strict:?}, reporting iteration returned {reported:?}"
        );
    }
}

#[test]
fn block_cut_short_by_a_new_block_is_reported_before_the_new_block() {
    let document = "BEGIN IONS\n\
SPECTRUMID=cut\n\
PEPMASS=100\n\
100 1\n\
BEGIN IONS\n\
SPECTRUMID=whole\n\
PEPMASS=100\n\
100 1\n\
END IONS\n";
    let mut records = reporting(document);

    let first = records.next();
    assert!(
        matches!(
            &first,
            Some(Err(MascotError::InvalidRecord { begin_line_number: 1, headers: reported, source }))
                if *reported == headers(&[("SPECTRUMID", "cut"), ("PEPMASS", "100")])
                    && matches!(
                        source.as_ref(),
                        MascotError::InputLine { line_number: 5, source, .. }
                            if matches!(source.as_ref(), MascotError::NestedIonSection { .. })
                    )
        ),
        "unexpected first item: {first:?}"
    );

    let second = records.next();
    assert!(
        is_record_with_spectrum_id(second.as_ref(), "whole"),
        "unexpected second item: {second:?}"
    );
    assert!(records.next().is_none());
}

#[test]
fn block_open_at_the_end_of_the_input_is_reported_once() {
    let unclosed = "BEGIN IONS\n\
SPECTRUMID=whole\n\
PEPMASS=100\n\
100 1\n\
END IONS\n\
BEGIN IONS\n\
SPECTRUMID=unclosed\n\
PEPMASS=100\n\
100 1\n";
    let mut records = reporting(unclosed);

    let first = records.next();
    assert!(
        is_record_with_spectrum_id(first.as_ref(), "whole"),
        "unexpected first item: {first:?}"
    );
    let second = records.next();
    assert!(
        matches!(
            &second,
            Some(Err(MascotError::InvalidRecord { begin_line_number: 6, headers: reported, source }))
                if *reported == headers(&[("SPECTRUMID", "unclosed"), ("PEPMASS", "100")])
                    && matches!(
                        source.as_ref(),
                        MascotError::UnclosedIonSection { begin_line_number: 6 }
                    )
        ),
        "unexpected second item: {second:?}"
    );
    assert!(records.next().is_none());
    assert!(records.next().is_none());

    let rejected_then_unclosed = "BEGIN IONS\nCHARGE=oops\nSPECTRUMID=unclosed\n";
    let items: Vec<Item> = reporting(rejected_then_unclosed).collect();
    assert!(
        matches!(
            items.as_slice(),
            [Err(MascotError::InvalidRecord { begin_line_number: 1, headers: reported, source })]
                if *reported == headers(&[("CHARGE", "oops"), ("SPECTRUMID", "unclosed")])
                    && matches!(source.as_ref(), MascotError::InputLine { line_number: 2, .. })
        ),
        "unexpected items: {items:?}"
    );
}

#[test]
fn lines_outside_ion_blocks_are_not_reported() {
    let document = "stray text\n\
SPECTRUMID=stray\n\
END IONS\n\
BEGIN IONS\n\
SPECTRUMID=whole\n\
PEPMASS=100\n\
100 1\n\
END IONS\n\
SPECTRUMID=trailing\n\
END IONS\n";

    let items: Vec<Item> = reporting(document).collect();

    assert!(
        matches!(items.as_slice(), [item] if is_record_with_spectrum_id(Some(item), "whole")),
        "unexpected items: {items:?}"
    );
}

#[test]
fn reporting_and_skipping_reject_the_same_blocks() {
    let document = "BEGIN IONS\n\
SPECTRUMID=bad header\n\
PEPMASS=100\n\
CHARGE=oops\n\
100 1\n\
END IONS\n\
stray text\n\
BEGIN IONS\n\
SPECTRUMID=kept 1\n\
PEPMASS=100\n\
100 1\n\
END IONS\n\
BEGIN IONS\n\
SPECTRUMID=no precursor\n\
100 1\n\
END IONS\n\
BEGIN IONS\n\
SPECTRUMID=bad header, cut short\n\
CHARGE=oops\n\
BEGIN IONS\n\
SPECTRUMID=cut short\n\
PEPMASS=100\n\
BEGIN IONS\n\
SPECTRUMID=kept 2\n\
PEPMASS=100\n\
100 1\n\
END IONS\n\
BEGIN IONS\n\
SPECTRUMID=unclosed\n\
PEPMASS=100\n";
    let spectrum_ids = |items: &[Item]| -> Vec<String> {
        items
            .iter()
            .filter_map(|item| item.as_ref().ok())
            .filter_map(|record| record.metadata().arbitrary_metadata_value("SPECTRUMID"))
            .map(ToString::to_string)
            .collect()
    };

    let mut skipping = MGFIter::<f64, _>::from_document(document).skipping_invalid_records();
    let skipped_items: Vec<Item> = skipping.by_ref().collect();
    let mut reporting = MGFIter::<f64, _>::from_document(document).reporting_invalid_records();
    let reported_items: Vec<Item> = reporting.by_ref().collect();

    let reported_spectrum_ids: Vec<Option<&str>> = reported_items
        .iter()
        .filter_map(|item| match item {
            Err(MascotError::InvalidRecord { headers, .. }) => Some(
                headers
                    .iter()
                    .find_map(|(key, value)| (key == "SPECTRUMID").then_some(value.as_str())),
            ),
            _ => None,
        })
        .collect();

    assert_eq!(
        reported_spectrum_ids,
        [
            Some("bad header"),
            Some("no precursor"),
            Some("bad header, cut short"),
            Some("cut short"),
            Some("unclosed"),
        ]
    );
    assert_eq!(spectrum_ids(&reported_items), ["kept 1", "kept 2"]);
    assert_eq!(spectrum_ids(&skipped_items), ["kept 1", "kept 2"]);
    assert_eq!(skipped_items.len(), 2);
    assert_eq!(reported_items.len(), 7);
    assert_eq!(skipping.skipped_records(), 5);
    assert_eq!(reporting.skipped_records(), 0);
}
