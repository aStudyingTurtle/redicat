use anyhow::Result;
use log::info;
use redicat_lib::call::editing::EditingType;
use redicat_lib::call::validation::{validate_input_files, ValidationConfig};
use redicat_lib::call::RedicatError;
use std::fs;
use std::path::Path;
use structopt::StructOpt;

#[derive(StructOpt, Debug, Clone)]
#[structopt(
    name = "call",
    about = "REDICAT analysis pipeline - Rust implementation",
    usage = "redicat call [OPTIONS] --input <H5AD> --fa <FASTA> --output <H5AD>\n        --site-white-list <TSV> [--include-bed <BED> | --exclude-bed <BED>]\n    redicat call [OPTIONS] --input <H5AD> --fa <FASTA> --output <H5AD>\n        (--include-bed <BED> | --exclude-bed <BED>)"
)]
pub struct CallArgs {
    #[structopt(long, help = "Input AnnData (.h5ad) file path")]
    pub input: String,

    #[structopt(long, help = "Output AnnData (.h5ad) file path")]
    pub output: String,

    #[structopt(long, default_value = "scei", possible_values = &["scei", "legacy"],
        help = "Output metric naming; legacy preserves the pre-0.4.3 schema until 0.4.4")]
    pub output_names: String,

    #[structopt(long, help = "Reference genome FASTA file path")]
    pub fa: String,

    /// Plain/gzip TSV. Without BED use the first two columns after the header.
    /// With BED use named CHR and POS columns (1-based). Omit to use H5AD sites.
    #[structopt(long, required_unless_one = &["include-bed", "exclude-bed"])]
    pub site_white_list: Option<String>,

    /// Keep candidate sites inside these BED regions (plain or gzip).
    #[structopt(long, conflicts_with = "exclude-bed")]
    pub include_bed: Option<String>,

    /// Keep candidate sites outside these BED regions (plain or gzip).
    #[structopt(long)]
    pub exclude_bed: Option<String>,

    /// Chromosome column for TSV + BED filtering.
    #[structopt(long, default_value = "CHR")]
    pub chr_col: String,

    /// 1-based position column for TSV + BED filtering.
    #[structopt(long, default_value = "POS")]
    pub pos_col: String,

    /// Export the sorted, unique whitelist before coverage filtering (.tsv or .tsv.gz).
    #[structopt(long)]
    pub output_site_list: Option<String>,

    #[structopt(
        long,
        default_value = "ag",
        help = "Editing type, one of ag, ac, at, ca, cg, ct"
    )]
    pub editingtype: EditingType,

    #[structopt(
        long,
        default_value = "0.1",
        help = "Maximum threshold for other mismatches"
    )]
    pub max_other_threshold: f64,

    #[structopt(
        long,
        default_value = "0.001",
        help = "Minimum threshold for edited mismatches"
    )]
    pub min_edited_threshold: f64,

    #[structopt(
        long,
        default_value = "0.001",
        help = "Minimum threshold for reference mismatches"
    )]
    pub min_ref_threshold: f64,

    #[structopt(short, long, help = "Number of threads to use (default: 4)")]
    pub threads: Option<usize>,

    #[structopt(long, default_value = "2", help = "Minimum coverage threshold")]
    pub min_coverage: u16,

    #[structopt(
        long,
        default_value = "128",
        help = "Memory budget metadata in GB; does not enforce a memory cap or automatic spilling"
    )]
    pub max_memory_gb: usize,

    #[structopt(long, help = "Dry run - validate inputs without processing")]
    pub dry_run: bool,
}

impl CallArgs {
    pub fn validate(&self) -> Result<(), RedicatError> {
        let config = ValidationConfig {
            max_other_threshold: self.max_other_threshold,
            min_edited_threshold: self.min_edited_threshold,
            min_ref_threshold: self.min_ref_threshold,
            min_coverage: self.min_coverage,
            num_threads: self.effective_threads(),
        };

        config.validate()?;
        info!("Configuration validation passed");

        let bed = self.include_bed.as_deref().or(self.exclude_bed.as_deref());
        let tsv = self.site_white_list.as_deref();
        if (tsv.is_none() || bed.is_none()) && (self.chr_col != "CHR" || self.pos_col != "POS") {
            return Err(RedicatError::InvalidInput(
                "--chr-col and --pos-col require both a TSV and a BED file".into(),
            ));
        }
        if self.chr_col == self.pos_col || self.chr_col.is_empty() || self.pos_col.is_empty() {
            return Err(RedicatError::InvalidInput(
                "Chromosome and position column names must be nonempty and distinct".into(),
            ));
        }
        if let Some(path) = bed {
            if !Path::new(path).is_file() {
                return Err(RedicatError::FileNotFound(format!(
                    "BED file not found: {}",
                    path
                )));
            }
        }
        let source = tsv.or(bed).ok_or_else(|| {
            RedicatError::InvalidInput("Provide a site whitelist or BED file".into())
        })?;
        validate_input_files(&self.input, &self.fa, source)?;
        if !self.output.ends_with(".h5ad") {
            return Err(RedicatError::InvalidInput(
                "Output file must have .h5ad extension".into(),
            ));
        }

        // Check aliases before the H5AD writer can replace an existing file.
        let index = format!("{}.fai", self.fa);
        let inputs = [
            Some(self.input.as_str()),
            Some(self.fa.as_str()),
            Some(&index),
            tsv,
            bed,
        ];
        let mut paths = inputs
            .iter()
            .flatten()
            .map(fs::canonicalize)
            .collect::<std::io::Result<Vec<_>>>()?;
        for output in std::iter::once(&self.output).chain(self.output_site_list.iter()) {
            let path = Path::new(output);
            let parent = path.parent().unwrap_or(Path::new(""));
            if !self.dry_run {
                fs::create_dir_all(parent)?;
            }
            let resolved = if path.exists() {
                path.canonicalize()?
            } else {
                let dir = if parent.as_os_str().is_empty() {
                    Path::new(".")
                } else {
                    parent
                };
                dir.canonicalize().unwrap_or_else(|_| dir.to_owned()).join(
                    path.file_name().ok_or_else(|| {
                        RedicatError::InvalidInput(format!("Invalid output: {}", output))
                    })?,
                )
            };
            if path.is_dir() || paths.contains(&resolved) {
                return Err(RedicatError::InvalidInput(format!(
                    "Output must be a separate file: {}",
                    output
                )));
            }
            paths.push(resolved);
        }
        info!("File validation passed");

        Ok(())
    }

    #[inline]
    pub fn effective_threads(&self) -> usize {
        self.threads.unwrap_or(4)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn output_naming_modes() {
        let base = [
            "call",
            "--input",
            "a.h5ad",
            "--output",
            "b.h5ad",
            "--fa",
            "ref.fa",
            "--site-white-list",
            "sites.tsv",
        ];
        assert_eq!(CallArgs::from_iter_safe(base).unwrap().output_names, "scei");
        for mode in ["scei", "legacy"] {
            let mut argv = base.to_vec();
            argv.extend(["--output-names", mode]);
            assert_eq!(CallArgs::from_iter_safe(argv).unwrap().output_names, mode);
        }
        let mut argv = base.to_vec();
        argv.extend(["--output-names", "invalid"]);
        assert!(CallArgs::from_iter_safe(argv).is_err());
    }
}
