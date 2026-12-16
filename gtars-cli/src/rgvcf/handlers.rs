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

    let mut fields: Map<String, Value> = stats
        .fields()
        .into_iter()
        .map(|(name, value)| (name.to_string(), json!(value)))
        .collect();
    fields.insert("unresolved".to_string(), json!(stats.unresolved));
    fields.insert("identity_digest".to_string(), json!(stats.identity_digest));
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
            json!({
                "name": c.name,
                "seq_digest": c.is_resolved().then_some(c.seq_digest.as_str()),
                "records": c.variant_count,
                "byte_offset": c.byte_offset,
                "byte_len": c.byte_len,
            })
        })
        .collect();
    let n_records: u64 = reader.chromosomes().iter().map(|c| c.variant_count).sum();
    let info = json!({
        "collection_digest": reader.collection_digest(),
        "identity_digest": reader.identity_digest(),
        "n_chroms": reader.chromosomes().len(),
        "n_records": n_records,
        "bytes_total": reader.byte_len(),
        "chromosomes": chroms,
    });
    println!("{}", serde_json::to_string_pretty(&info)?);
    Ok(())
}
