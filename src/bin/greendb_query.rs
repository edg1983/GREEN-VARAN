use anyhow::{Context, Result};
use clap::Parser;
use greenvaran::cli::GenomeBuild;
use greenvaran::items::get_items;
use greenvaran::logging::{format_elapsed, DualLogger};
use rusqlite::{params_from_iter, types::ValueRef, Connection, OpenFlags};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

const GREENDB_VERSIONS: &[&str] = &["v2.0", "v2.5", "v3.0"];

const TABLES: &[(&str, &[&str])] = &[
    (
        "regions",
        &[
            "regionID",
            "chrom",
            "start",
            "stop",
            "type",
            "std_type",
            "DB_source",
            "detection_method",
            "PhyloP100_median",
            "constraint_pct",
            "controlled_genes",
            "controlled_genes_ensg",
            "closestGene_symbol",
            "closestGene_ensg",
            "closestGene_dist",
            "closestProtGene_symbol",
            "closestProtGene_ensg",
            "closestProtGene_dist",
            "cell_or_tissues",
            "phenotype",
        ],
    ),
    (
        "gene_details",
        &[
            "regionID",
            "chrom",
            "start",
            "stop",
            "std_type",
            "controlled_gene",
            "controlled_gene_ensg",
            "same_TAD",
            "detection_method",
            "tissue_of_interaction",
        ],
    ),
    (
        "pheno_details",
        &[
            "regionID",
            "chrom",
            "start",
            "stop",
            "std_type",
            "phenotype",
            "detection_method",
            "DB_source",
        ],
    ),
    (
        "DNase",
        &[
            "regionID",
            "DNase_chrom",
            "DNase_start",
            "DNase_stop",
            "DNase_ID",
            "DNase_cell_or_tissue",
        ],
    ),
    (
        "dbSuper",
        &[
            "regionID",
            "dbSuper_chrom",
            "dbSuper_start",
            "dbSuper_stop",
            "dbSuper_ID",
            "dbSuper_cell_or_tissue",
        ],
    ),
    (
        "TFBS",
        &[
            "regionID",
            "TFBS_chrom",
            "TFBS_start",
            "TFBS_stop",
            "TF_name",
            "TFBS_cell_or_tissue",
        ],
    ),
    (
        "UCNE",
        &[
            "regionID",
            "UCNE_chrom",
            "UCNE_start",
            "UCNE_stop",
            "UCNE_ID",
        ],
    ),
];

#[derive(Debug, Parser)]
#[command(name = "greendb_query", about = "Query GREEN-DB SQLite database")]
struct Args {
    /// GREEN-DB SQlite file .db
    #[arg(short = 'd', long = "db")]
    db: Option<PathBuf>,

    /// output prefix. A file prefix for --regions or a directory for --tab
    #[arg(short = 'o', long = "out")]
    out: Option<String>,

    /// input tab-separated file [col1:varid, col2:regiond_IDs]
    #[arg(short = 't', long = "tab")]
    tab: Option<PathBuf>,

    /// list of region IDs. either comma-separated list of txt file
    #[arg(short = 'r', long = "regids")]
    regids: Option<String>,

    /// list of variants (chr_pos_ref_alt). either comma-separated list of txt file
    #[arg(short = 'v', long = "variants")]
    variants: Option<String>,

    /// genome build for query
    #[arg(short = 'g', long = "genome", value_enum, default_value = "GRCh38")]
    genome: GenomeBuild,

    /// Log file. Default is greenvaran_[now].log
    #[arg(long = "log")]
    log: Option<String>,
}

#[derive(Debug, Clone)]
struct QueryInterval {
    chrom: String,
    start: i64,
    stop: i64,
}

fn parse_variant_id(v: &str) -> Option<(String, i64, i64)> {
    let fields: Vec<&str> = v.split('_').collect();
    if fields.len() == 4 {
        let start = fields[1].parse::<i64>().ok()?;
        Some((fields[0].to_string(), start, start))
    } else if fields.len() == 5 {
        let start = fields[1].parse::<i64>().ok()?;
        let stop = fields[2].parse::<i64>().ok()?;
        Some((fields[0].to_string(), start, stop))
    } else {
        None
    }
}

fn make_interval_from_row(row: &[String], idx: [usize; 3]) -> Option<QueryInterval> {
    let chrom = row.get(idx[0])?.replace("chr", "");
    let start = row.get(idx[1])?.parse::<i64>().ok()?;
    let stop = row.get(idx[2])?.parse::<i64>().ok()?;
    if start > stop {
        return None;
    }
    Some(QueryInterval { chrom, start, stop })
}

/// Match Nim's `vinterval.overlap(rinterval)` overlap_n > 0 check cleanly without NaN division.
#[inline]
fn intervals_overlap_n(x: &QueryInterval, y: &QueryInterval) -> i64 {
    if x.chrom != y.chrom {
        return 0;
    }
    if x.start <= y.start {
        x.stop - y.start
    } else {
        y.stop - x.start
    }
}

fn build_query_sql(table: &str, build: &str, n_ids: usize) -> String {
    let placeholders = vec!["?"; n_ids].join(",");
    match table {
        "DNase" | "TFBS" => format!(
            "SELECT r.regionID AS regionID, \
            t.chromosome AS {table}_chrom, \
            t.start AS {table}_start, \
            t.stop AS {table}_stop, \
            t.name AS {table}_name, \
            tt.cell_or_tissue AS {table}_tissue \
            FROM {build}_Regions AS r \
            INNER JOIN {build}_regionID_to_{table} AS link ON r.regionID = link.regionID \
            INNER JOIN {build}_{table} AS t ON link.link_ID = t.regionID \
            INNER JOIN {build}_{table}_tissues AS tt ON t.regionID = tt.regionID \
            WHERE r.regionID IN ({placeholders})"
        ),
        "dbSuper" => format!(
            "SELECT r.regionID AS regionID, \
            t.chromosome AS {table}_chrom, \
            t.start AS {table}_start, \
            t.stop AS {table}_stop, \
            t.regionID AS {table}_name, \
            tt.cell_or_tissue AS {table}_tissue \
            FROM {build}_Regions AS r \
            INNER JOIN regionID_to_{table} AS link ON r.regionID = link.regionID \
            INNER JOIN {build}_{table} AS t ON link.link_ID = t.regionID \
            INNER JOIN {table}_tissues AS tt ON t.regionID = tt.regionID \
            WHERE r.regionID IN ({placeholders})"
        ),
        "UCNE" => format!(
            "SELECT r.regionID AS regionID, \
            t.chromosome AS {table}_chrom, \
            t.start AS {table}_start, \
            t.stop AS {table}_stop, \
            t.regionID AS {table}_name \
            FROM {build}_Regions AS r \
            INNER JOIN regionID_to_{table} AS link ON r.regionID = link.regionID \
            INNER JOIN {build}_{table} AS t ON link.link_ID = t.regionID \
            WHERE r.regionID IN ({placeholders})"
        ),
        "regions" => format!(
            "SELECT r.regionID, r.chromosome, r.start, r.stop, \
            r.type, r.std_type, r.DB_source, \
            (SELECT GROUP_CONCAT(DISTINCT m.method) FROM methods AS m WHERE m.regionID = r.regionID), \
            r.PhyloP100_median, r.constrain_pct, \
            (SELECT GROUP_CONCAT(COALESCE(NULLIF(g.gene_symbol,''),'NA') || char(31) || COALESCE(NULLIF(g.ensembl_id,''),'NA'), char(30)) FROM genes AS g WHERE g.regionID = r.regionID), \
            r.closestGene_symbol, r.closestGene_ensg, r.closestGene_dist, \
            r.closestProt_symbol, r.closestProt_ensg, r.closestProt_dist, \
            (SELECT GROUP_CONCAT(DISTINCT t.cell_or_tissue) FROM tissues AS t WHERE t.regionID = r.regionID), \
            (SELECT GROUP_CONCAT(DISTINCT p.phenotype) FROM phenos AS p WHERE p.regionID = r.regionID) \
            FROM {build}_Regions AS r \
            WHERE r.regionID IN ({placeholders})"
        ),
        "gene_details" => format!(
            "SELECT r.regionID, r.chromosome, r.start, r.stop, r.std_type, \
            g.gene_symbol, g.ensembl_id, g.sameTAD, m.method, t.cell_or_tissue \
            FROM {build}_Regions AS r \
            LEFT JOIN genes AS g ON r.regionID = g.regionID \
            LEFT JOIN tissues AS t ON g.interactionID = t.regionID \
            LEFT JOIN methods AS m ON g.interactionID = m.regionID \
            WHERE r.regionID IN ({placeholders})"
        ),
        "pheno_details" => format!(
            "SELECT r.regionID, r.chromosome, r.start, r.stop, r.std_type, \
            p.phenotype, p.method, p.DB_source \
            FROM {build}_Regions AS r \
            LEFT JOIN phenos AS p ON r.regionID = p.regionID \
            WHERE r.regionID IN ({placeholders})"
        ),
        _ => unreachable!(),
    }
}

#[inline]
fn strip_ensg_version(raw: &str) -> String {
    let s = raw.trim();
    if s.starts_with("ENSG") {
        s.split('.').next().unwrap_or(s).to_string()
    } else {
        s.to_string()
    }
}

/// Expand packed `sym\x1fensg\x1e...` column into sorted, deduplicated, strictly aligned
/// `(controlled_genes, controlled_genes_ensg)` comma-separated strings.
fn expand_aligned_region_genes(packed: &str) -> (String, String) {
    if packed.is_empty() {
        return (String::new(), String::new());
    }
    let mut pairs: Vec<(String, String)> = Vec::new();
    for item in packed.split('\x1e') {
        if item.is_empty() {
            continue;
        }
        let (sym_raw, ensg_raw) = item.split_once('\x1f').unwrap_or((item, "NA"));
        let sym = if sym_raw.trim().is_empty() {
            "NA".to_string()
        } else {
            sym_raw.trim().to_string()
        };
        let ensg = if ensg_raw.trim().is_empty() {
            "NA".to_string()
        } else {
            strip_ensg_version(ensg_raw)
        };
        if let Some(existing) = pairs.iter_mut().find(|(s, _)| s == &sym && sym != "NA") {
            if existing.1 == "NA" && ensg != "NA" {
                existing.1 = ensg;
            }
        } else if !pairs.iter().any(|p| p.0 == sym && p.1 == ensg) {
            pairs.push((sym, ensg));
        }
    }
    pairs.sort();
    let syms = pairs.iter().map(|p| p.0.as_str()).collect::<Vec<_>>().join(",");
    let ensgs = pairs.iter().map(|p| p.1.as_str()).collect::<Vec<_>>().join(",");
    (syms, ensgs)
}

fn value_to_string(v: ValueRef<'_>) -> String {
    match v {
        ValueRef::Null => String::new(),
        ValueRef::Integer(i) => i.to_string(),
        ValueRef::Real(f) => {
            if f.is_finite() && f.fract() == 0.0 && f.abs() < 1e15 {
                format!("{f:.1}")
            } else {
                format!("{f}")
            }
        }
        ValueRef::Text(t) => String::from_utf8_lossy(t).into_owned(),
        ValueRef::Blob(b) => String::from_utf8_lossy(b).into_owned(),
    }
}

fn make_tables(
    conn: &Connection,
    regions: &[String],
    build: &str,
    out_prefix: &str,
    variant: Option<&str>,
    logger: &DualLogger,
) -> Result<bool> {
    let mut run_ok = true;
    let parsed_var: Option<Option<QueryInterval>> = variant.map(|v| {
        parse_variant_id(v).and_then(|(c, st, en)| {
            if st > en {
                None
            } else {
                Some(QueryInterval {
                    chrom: c.replace("chr", ""),
                    start: st,
                    stop: en,
                })
            }
        })
    });

    for &(table, header) in TABLES {
        let out_path = format!("{out_prefix}.{table}.tsv");
        let file = File::create(&out_path)
            .with_context(|| format!("Failed to create output table: {out_path}"))?;
        let mut w = BufWriter::with_capacity(64 * 1024, file);

        if variant.is_some() {
            writeln!(w, "{}\tVariantID", header.join("\t"))?;
        } else {
            writeln!(w, "{}", header.join("\t"))?;
        }

        if regions.is_empty() {
            w.flush()?;
            continue;
        }

        // Chunk IN (...) parameters safely under SQLite variable limit (32766)
        for chunk in regions.chunks(10_000) {
            let sql = build_query_sql(table, build, chunk.len());
            let mut stmt = conn.prepare(&sql)?;
            let col_count = stmt.column_count();
            let mut rows = stmt.query(params_from_iter(chunk.iter()))?;

            while let Some(row) = rows.next()? {
                let mut cols: Vec<String> = Vec::with_capacity(col_count + 1);
                for c in 0..col_count {
                    cols.push(value_to_string(row.get_ref(c)?));
                }
                if table == "regions" {
                    let (syms, ensgs) = expand_aligned_region_genes(&cols[10]);
                    cols[10] = syms;
                    cols.insert(11, ensgs);
                    cols[13] = strip_ensg_version(&cols[13]);
                    cols[16] = strip_ensg_version(&cols[16]);
                } else if table == "gene_details" {
                    cols[6] = strip_ensg_version(&cols[6]);
                }

                if let Some(var_str) = variant {
                    let varout = match parsed_var.as_ref().unwrap() {
                        Some(v_iv) => match make_interval_from_row(&cols, [1, 2, 3]) {
                            Some(r_iv) => {
                                if intervals_overlap_n(v_iv, &r_iv) > 0 {
                                    var_str
                                } else {
                                    "NOVARIANT"
                                }
                            }
                            None => {
                                logger.debug(&format!(
                                    "Error occurred parsing interval for region {} and variant {var_str}",
                                    cols.first().map(|s| s.as_str()).unwrap_or("")
                                ));
                                run_ok = false;
                                "NA"
                            }
                        },
                        None => {
                            logger.debug(&format!("Failed to parse variant {var_str}"));
                            run_ok = false;
                            "NA"
                        }
                    };
                    writeln!(w, "{}\t{varout}", cols.join("\t"))?;
                } else {
                    writeln!(w, "{}", cols.join("\t"))?;
                }
            }
        }
        w.flush()?;
    }

    Ok(run_ok)
}

fn run() -> Result<()> {
    let args = Args::parse();
    let out_str = args.out.as_deref().unwrap_or("");
    let logger = DualLogger::new(args.log.as_deref(), out_str)?;

    let mut start_time = Instant::now();
    logger.info("=== GREEN-DB QUERY ===");
    logger.info(&format!(
        "Compatible with GREEN-DB ver: {GREENDB_VERSIONS:?}"
    ));
    logger.info(&format!("Genome build: {}", args.genome.as_str()));
    if let Some(ref db) = args.db {
        logger.info(&format!("Open database from: {}", db.display()));
    }

    let (db_path, out_prefix) = match (&args.db, &args.out) {
        (Some(d), Some(o)) if !o.is_empty() => (d, o.as_str()),
        _ => {
            logger.fatal("One of --db, --genome or --out is missing");
            std::process::exit(1);
        }
    };

    let mode_count = args.regids.is_some() as u8
        + args.tab.is_some() as u8
        + args.variants.is_some() as u8;
    if mode_count == 0 {
        logger.fatal("One of --regids, --tab or --variants must be provided");
        std::process::exit(1);
    }
    if mode_count > 1 {
        logger.fatal("Only one of --regids, --tab or --variants can be used");
        std::process::exit(1);
    }

    let conn = Connection::open_with_flags(
        db_path,
        OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX,
    )
    .with_context(|| format!("Failed to open SQLite database: {}", db_path.display()))?;
    let _ = conn.execute_batch("PRAGMA cache_size = -65536; PRAGMA temp_store = MEMORY;");

    let build = args.genome.as_str();
    let mut warning = false;

    if let Some(ref regids_arg) = args.regids {
        let regions = get_items(Some(regids_arg), "regions", false);
        logger.info(&format!("Regions in input: {}", regions.len()));
        make_tables(&conn, &regions, build, out_prefix, None, &logger)?;
    } else if let Some(ref tab_path) = args.tab {
        logger.info(&format!("Reading from: {}", tab_path.display()));
        let file = File::open(tab_path)
            .with_context(|| format!("Failed to open tab file: {}", tab_path.display()))?;
        let reader = BufReader::new(file);
        let mut n = 0usize;
        let mut nregions = 0usize;
        for line in reader.lines() {
            let line = line?;
            if line.is_empty() {
                continue;
            }
            n += 1;
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 2 {
                continue;
            }
            let var_id = fields[0];
            let dir = format!("{out_prefix}/{var_id}");
            fs::create_dir_all(&dir)?;
            let sub_prefix = format!("{dir}/{var_id}");
            let regions: Vec<String> = fields[1]
                .split(',')
                .filter(|s| !s.is_empty())
                .map(|s| s.to_string())
                .collect();
            nregions += regions.len();
            if !make_tables(&conn, &regions, build, &sub_prefix, Some(var_id), &logger)? {
                warning = true;
            }
        }
        logger.info(&format!(
            "{n} variants and {nregions} regions processed from input"
        ));
    } else if let Some(ref var_arg) = args.variants {
        let variants = get_items(Some(var_arg), "variants", false);
        logger.info(&format!("Variants in input: {}", variants.len()));
        let mut nregions = 0usize;
        let query_sql = format!(
            "SELECT regionID FROM {build}_Regions WHERE chromosome = ? AND start <= ? AND stop >= ?"
        );
        let mut stmt = conn.prepare(&query_sql)?;

        for v in &variants {
            let dir = format!("{out_prefix}/{v}");
            fs::create_dir_all(&dir)?;
            let sub_prefix = format!("{dir}/{v}");

            let mut regions = Vec::new();
            match parse_variant_id(v) {
                Some((chrom, start, stop)) => {
                    let mut rows = stmt.query(rusqlite::params![chrom, start, stop])?;
                    while let Some(row) = rows.next()? {
                        regions.push(row.get::<_, String>(0)?);
                    }
                }
                None => {
                    logger.debug(&format!("Failed to parse variant {v}"));
                    warning = true;
                }
            }
            nregions += regions.len();
            logger.debug(&format!("{} regions extracted for variant {v}", regions.len()));
            if !make_tables(&conn, &regions, build, &sub_prefix, Some(v), &logger)? {
                warning = true;
            }
        }
        logger.info(&format!(
            "Total of {nregions} regions extracted for input variants"
        ));
    }

    if warning {
        logger.error("Some regions of variants failed to parse, see log for more information");
    }
    logger.info(&format!(
        "All done - Completed in {}",
        format_elapsed(&mut start_time)
    ));
    Ok(())
}

fn main() {
    if let Err(err) = run() {
        eprintln!("FATAL: {err:#}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_greendb_query_ensg_alignment() {
        let con = Connection::open_in_memory().unwrap();
        con.execute_batch(
            "
            CREATE TABLE GRCh38_Regions (
                chromosome TEXT, start INTEGER, stop INTEGER, regionID TEXT,
                type TEXT, std_type TEXT, n_originalRegions INTEGER, DB_source TEXT,
                PhyloP20_mean FLOAT, PhyloP20_median FLOAT, PhyloP20_max FLOAT,
                PhyloP100_mean FLOAT, PhyloP100_median FLOAT, PhyloP100_max FLOAT,
                constrain_pct FLOAT,
                closestGene_ensg TEXT, closestGene_symbol TEXT, closestGene_dist INTEGER,
                closestProt_ensg TEXT, closestProt_symbol TEXT, closestProt_dist INTEGER,
                closestGene_TSS_ensg TEXT, closestGene_TSS_symbol TEXT, closestGene_TSS_dist INTEGER,
                closestProt_TSS_ensg TEXT, closestProt_TSS_symbol TEXT, closestProt_TSS_dist INTEGER
            );
            CREATE TABLE genes (
                interactionID TEXT, regionID TEXT, originalID TEXT,
                gene_symbol TEXT, ensembl_id TEXT, confidence FLOAT,
                DB_source TEXT, sameTAD BOOLEAN
            );
            CREATE TABLE tissues (regionID TEXT, originalID TEXT, cell_or_tissue TEXT, DB_source TEXT);
            CREATE TABLE methods (regionID TEXT, originalID TEXT, method TEXT, DB_source TEXT);
            CREATE TABLE phenos (regionID TEXT, originalID TEXT, phenotype TEXT, phenoID TEXT, method TEXT, DB_source TEXT);
            CREATE TABLE GRCh38_TFBS (chromosome TEXT, start INTEGER, stop INTEGER, regionID TEXT, name TEXT, score INTEGER);
            CREATE TABLE GRCh38_TFBS_tissues (regionID TEXT, cell_or_tissue TEXT, DB_source TEXT);
            CREATE TABLE GRCh38_regionID_to_TFBS (regionID TEXT, link_ID TEXT, region_overlap REAL, link_overlap REAL);
            CREATE TABLE GRCh38_DNase (chromosome TEXT, start INTEGER, stop INTEGER, regionID TEXT, name INTEGER, score INTEGER);
            CREATE TABLE GRCh38_DNase_tissues (regionID TEXT, cell_or_tissue TEXT, DB_source TEXT);
            CREATE TABLE GRCh38_regionID_to_DNase (regionID TEXT, link_ID TEXT, region_overlap REAL, link_overlap REAL);
            CREATE TABLE GRCh38_dbSuper (chromosome TEXT, start INTEGER, stop INTEGER, regionID TEXT);
            CREATE TABLE dbSuper_tissues (regionID TEXT, cell_or_tissue TEXT, DB_source TEXT);
            CREATE TABLE regionID_to_dbSuper (regionID TEXT, link_ID TEXT, region_overlap REAL, link_overlap REAL);
            CREATE TABLE GRCh38_UCNE (regionID TEXT, chromosome TEXT, start INTEGER, stop INTEGER);
            CREATE TABLE regionID_to_UCNE (regionID TEXT, link_ID TEXT, region_overlap REAL, link_overlap REAL);

            INSERT INTO GRCh38_Regions VALUES (
                'chr1', 100, 200, '1_enh', 'PLS', 'enhancer', 1, 'ENCODE',
                0, 0, 0, 1.5, 1.5, 1.5, 0.9,
                'ENSG000001.2', 'G_CLOSEST', 0,
                'ENSG000002.4', 'G_PROT', 50,
                'ENSG000001.2', 'G_CLOSEST', 0,
                'ENSG000002.4', 'G_PROT', 50
            );
            INSERT INTO genes VALUES ('i1', '1_enh', 'o1', 'GENE_B', 'ENSG0000020.1', 0.9, 'GTEx', 1);
            INSERT INTO genes VALUES ('i2', '1_enh', 'o2', 'GENE_A', 'ENSG0000010.3', 0.8, 'ABC', 1);
            INSERT INTO genes VALUES ('i3', '1_enh', 'o3', 'GENE_A', '', 0.7, 'CUR', 1);
            INSERT INTO methods VALUES ('1_enh', 'o1', 'SuSiE', 'GTEx');
            INSERT INTO tissues VALUES ('1_enh', 'o1', 'Liver', 'GTEx');
            ",
        )
        .unwrap();

        let tmp_prefix = std::env::temp_dir().join(format!("gq_test_{}", std::process::id()));
        let prefix_str = tmp_prefix.to_string_lossy().into_owned();
        let logger = DualLogger::console_only();
        make_tables(
            &con,
            &["1_enh".to_string()],
            "GRCh38",
            &prefix_str,
            None,
            &logger,
        )
        .unwrap();

        let reg_tsv = std::fs::read_to_string(format!("{prefix_str}.regions.tsv")).unwrap();
        let reg_lines: Vec<&str> = reg_tsv.lines().collect();
        assert_eq!(reg_lines.len(), 2);
        let hdr: Vec<&str> = reg_lines[0].split('\t').collect();
        let row: Vec<&str> = reg_lines[1].split('\t').collect();
        assert_eq!(hdr.len(), row.len());
        let idx_cg = hdr.iter().position(|&h| h == "controlled_genes").unwrap();
        let idx_ce = hdr.iter().position(|&h| h == "controlled_genes_ensg").unwrap();
        let idx_cl = hdr.iter().position(|&h| h == "closestGene_ensg").unwrap();
        let idx_cp = hdr.iter().position(|&h| h == "closestProtGene_ensg").unwrap();
        assert_eq!(row[idx_cg], "GENE_A,GENE_B");
        assert_eq!(row[idx_ce], "ENSG0000010,ENSG0000020");
        assert_eq!(row[idx_cl], "ENSG000001");
        assert_eq!(row[idx_cp], "ENSG000002");

        let gd_tsv = std::fs::read_to_string(format!("{prefix_str}.gene_details.tsv")).unwrap();
        assert!(gd_tsv.contains("controlled_gene\tcontrolled_gene_ensg\t"));
        assert!(gd_tsv.contains("GENE_B\tENSG0000020\t"));

        for (t, _) in TABLES {
            let _ = std::fs::remove_file(format!("{prefix_str}.{t}.tsv"));
        }
    }
}
