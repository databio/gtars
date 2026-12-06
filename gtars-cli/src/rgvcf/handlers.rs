use std::path::Path;

use anyhow::{Context, Result};
use clap::ArgMatches;
use serde_json::{Map, Value, json};

use gtars_refget::store::RefgetStore;
use gtars_rgvcf::RgvcfReader;
use gtars_vrs::rgvcf_input::encode_vcf_with_store;

pub fn run_rgvcf(matches: &ArgMatches) -> Result<()> {
    match matches.subcommand() {
        Some((super::cli::RGVCF_ENCODE, sub)) => run_encode(sub),
        Some((super::cli::RGVCF_INFO, sub)) => run_info(sub),
        _ => unreachable!("rgvcf subcommand not found"),
    }
}

fn run_encode(matches: &ArgMatches) -> Result<()> {
    let vcf = matches.get_one::<String>("vcf").expect("vcf is required");
    let store_path = matches.get_one::<String>("store").expect("--store is required");
    let out = matches.get_one::<String>("output").expect("--output is required");
    let collection = matches.get_one::<String>("collection").map(|s| s.as_str());

    let mut store = RefgetStore::open_local(store_path)
        .with_context(|| format!("open RefgetStore {store_path}"))?;
    let stats = encode_vcf_with_store(&mut store, collection, Path::new(vcf), Path::new(out))?;

    let fields: Map<String, Value> = stats
        .fields()
        .into_iter()
        .map(|(name, value)| (name.to_string(), json!(value)))
        .collect();
    println!("{}", serde_json::to_string_pretty(&fields)?);
    Ok(())
}

fn run_info(matches: &ArgMatches) -> Result<()> {
    let file = matches.get_one::<String>("file").expect("file is required");
    let reader = RgvcfReader::open(file)?;
    let chroms: Vec<Value> = reader
        .chromosomes()
        .iter()
        .map(|c| {
            // An all-zero digest marks a chromosome the encoder could not
            // find in the collection.
            let resolved = c.seq_digest.bytes().any(|b| b != 0);
            json!({
                "name": c.name,
                "seq_digest": if resolved { Value::from(c.seq_digest.as_str()) } else { Value::Null },
                "records": c.variant_count,
                "stream_byte_offset": c.stream_byte_offset,
                "stream_byte_len": c.stream_byte_len,
            })
        })
        .collect();
    let n_records: u64 = reader.chromosomes().iter().map(|c| c.variant_count as u64).sum();
    let info = json!({
        "collection_digest": reader.collection_digest(),
        "n_chroms": reader.chromosomes().len(),
        "n_records": n_records,
        "n_sidecar_entries": reader.sidecar_entry_offsets().len(),
        "bytes_total": reader.mmap_slice().len(),
        "chromosomes": chroms,
    });
    println!("{}", serde_json::to_string_pretty(&info)?);
    Ok(())
}
