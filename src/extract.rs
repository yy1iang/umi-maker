use crate::fastq::FastqParser;
use crate::processor::{UmiLocation, UmiRead};
use crossbeam_channel::bounded;
use indicatif::{ProgressBar, ProgressStyle};
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::thread;
use std::time::Instant;

pub struct ExtractConfig {
    pub umi_len: usize,
    pub umi_loc: UmiLocation,
    pub umi_read: UmiRead,
    pub threads: usize,
    pub memory: usize,
}

fn pigz_available() -> bool {
    Command::new("pigz")
        .arg("--version")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .is_ok()
}

fn count_reads(path: &Path) -> Result<u64, Box<dyn std::error::Error>> {
    let tool = if pigz_available() { "pigz" } else { "gzip" };
    let output = Command::new(tool)
        .arg("-dc")
        .arg("-p")
        .arg("4")
        .arg(path)
        .stdout(Stdio::piped())
        .spawn()?;

    let mut reader = BufReader::new(output.stdout.expect("stdout"));
    let mut line_count: u64 = 0;
    let mut buf = vec![0u8; 1024 * 1024];

    loop {
        let n = reader.read(&mut buf)?;
        if n == 0 {
            break;
        }
        for byte in &buf[..n] {
            if *byte == b'\n' {
                line_count += 1;
            }
        }
    }

    Ok(line_count / 4)
}

fn calculate_buffer_size(memory_mb: usize, threads: usize) -> usize {
    let total_bytes = memory_mb * 1024 * 1024;
    let per_thread = total_bytes / threads.max(1) / 4;
    per_thread.max(1024 * 1024)
}

pub fn extract_single_end(
    input_path: &Path,
    output_path: &Path,
    config: ExtractConfig,
) -> Result<u64, Box<dyn std::error::Error>> {
    let start = Instant::now();
    let use_pigz = pigz_available();
    let tool = if use_pigz { "pigz" } else { "gzip" };

    eprintln!("[INFO] Extracting UMIs from single-end: {:?}", input_path);
    eprintln!("[INFO] Counting reads in input file...");
    let total_reads = count_reads(input_path)?;
    eprintln!("[INFO] Total reads: {}", total_reads);

    let buffer_size = calculate_buffer_size(config.memory, config.threads);
    let channel_size = (config.memory / 4).max(2);

    eprintln!(
        "[INFO] Buffer size: {} MB, Channel size: {}",
        buffer_size / 1024 / 1024,
        channel_size
    );

    let processed = Arc::new(AtomicU64::new(0));
    let (tx, rx) = bounded::<Vec<Vec<u8>>>(channel_size);

    let writer = {
        let output_path = output_path.to_path_buf();
        let threads = config.threads;
        thread::spawn(move || {
            let mut child = Command::new(tool)
                .arg("-c")
                .arg("-p")
                .arg(threads.to_string())
                .stdin(Stdio::piped())
                .stdout(File::create(&output_path).expect("Create output"))
                .spawn()
                .expect("Spawn compress");
            let mut stdin = child.stdin.take().expect("stdin");
            for batch in rx {
                for record in &batch {
                    let _ = stdin.write_all(record);
                }
            }
            drop(stdin);
            let _ = child.wait();
        })
    };

    let mut decompress = Command::new(tool)
        .arg("-dc")
        .arg("-p")
        .arg(config.threads.to_string())
        .arg(input_path)
        .stdout(Stdio::piped())
        .spawn()?;

    let mut reader = BufReader::new(decompress.stdout.take().expect("stdout"));
    let mut buffer = vec![0u8; buffer_size];
    let mut leftover: Vec<u8> = Vec::new();

    let pb = Arc::new(ProgressBar::new(total_reads));
    pb.set_style(
        ProgressStyle::default_bar()
            .template("[{bar:40.cyan/blue}] {pos}/{len} reads ETA: {eta}")
            .expect("Invalid template")
            .progress_chars("#>-"),
    );

    eprintln!("[INFO] Extracting UMIs from reads:");

    let umi_len = config.umi_len;

    loop {
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }

        let mut chunk = Vec::with_capacity(leftover.len() + n);
        chunk.extend_from_slice(&leftover);
        chunk.extend_from_slice(&buffer[..n]);
        leftover.clear();

        let records = FastqParser::parse_records(&chunk);

        if records.is_empty() {
            leftover = chunk;
            continue;
        }

        let start_idx = processed.load(Ordering::Relaxed) as usize;

        let processed_batch: Vec<Vec<u8>> = records
            .into_par_iter()
            .enumerate()
            .map(|(i, record)| {
                let record_idx = start_idx + i;
                extract_umi_from_record(&record, umi_len, config.umi_loc, record_idx)
            })
            .collect();

        processed.fetch_add(processed_batch.len() as u64, Ordering::Relaxed);
        pb.set_position(processed.load(Ordering::Relaxed));

        let num_records = processed_batch.len();
        if tx.send(processed_batch).is_err() {
            break;
        }

        let end_pos = find_record_end(&chunk, num_records);
        if end_pos < chunk.len() {
            leftover = chunk[end_pos..].to_vec();
        }
    }

    drop(tx);
    writer.join().expect("writer join");
    decompress.wait()?;

    let total = processed.load(Ordering::Relaxed);
    let elapsed = start.elapsed();
    pb.finish();

    eprintln!(
        "[INFO] Processed {} reads in {:.2}s ({:.0} reads/s)",
        total,
        elapsed.as_secs_f64(),
        total as f64 / elapsed.as_secs_f64()
    );
    eprintln!("[INFO] Output file: {:?}", output_path);
    eprintln!("[INFO] Done");

    Ok(total)
}

pub fn extract_paired_end(
    input_r1: &Path,
    input_r2: &Path,
    output_r1: &Path,
    output_r2: &Path,
    config: ExtractConfig,
) -> Result<u64, Box<dyn std::error::Error>> {
    let start = Instant::now();
    let use_pigz = pigz_available();
    let tool = if use_pigz { "pigz" } else { "gzip" };

    eprintln!(
        "[INFO] Extracting UMIs from paired-end: {:?} + {:?}",
        input_r1, input_r2
    );
    eprintln!("[INFO] Counting reads in input file...");
    let total_reads = count_reads(input_r1)?;
    eprintln!("[INFO] Total read pairs: {}", total_reads);

    let buffer_size = calculate_buffer_size(config.memory, config.threads);
    let channel_size = (config.memory / 4).max(2);

    eprintln!(
        "[INFO] Buffer size: {} MB, Channel size: {}",
        buffer_size / 1024 / 1024,
        channel_size
    );

    let processed = Arc::new(AtomicU64::new(0));

    let (tx_r1, rx_r1) = bounded::<Vec<Vec<u8>>>(channel_size);
    let (tx_r2, rx_r2) = bounded::<Vec<Vec<u8>>>(channel_size);

    let writer_r1 = {
        let output = output_r1.to_path_buf();
        let threads = config.threads;
        thread::spawn(move || {
            let mut child = Command::new(tool)
                .arg("-c")
                .arg("-p")
                .arg(threads.to_string())
                .stdin(Stdio::piped())
                .stdout(File::create(&output).expect("create R1"))
                .spawn()
                .expect("spawn R1");
            let mut stdin = child.stdin.take().expect("stdin R1");
            for batch in rx_r1 {
                for rec in &batch {
                    let _ = stdin.write_all(rec);
                }
            }
            drop(stdin);
            let _ = child.wait();
        })
    };

    let writer_r2 = {
        let output = output_r2.to_path_buf();
        let threads = config.threads;
        thread::spawn(move || {
            let mut child = Command::new(tool)
                .arg("-c")
                .arg("-p")
                .arg(threads.to_string())
                .stdin(Stdio::piped())
                .stdout(File::create(&output).expect("create R2"))
                .spawn()
                .expect("spawn R2");
            let mut stdin = child.stdin.take().expect("stdin R2");
            for batch in rx_r2 {
                for rec in &batch {
                    let _ = stdin.write_all(rec);
                }
            }
            drop(stdin);
            let _ = child.wait();
        })
    };

    let mut dec_r1 = Command::new(tool)
        .arg("-dc")
        .arg("-p")
        .arg(config.threads.to_string())
        .arg(input_r1)
        .stdout(Stdio::piped())
        .spawn()?;
    let mut reader_r1 = BufReader::new(dec_r1.stdout.take().expect("R1 stdout"));

    let mut dec_r2 = Command::new(tool)
        .arg("-dc")
        .arg("-p")
        .arg(config.threads.to_string())
        .arg(input_r2)
        .stdout(Stdio::piped())
        .spawn()?;
    let mut reader_r2 = BufReader::new(dec_r2.stdout.take().expect("R2 stdout"));

    let mut buffer_r1 = vec![0u8; buffer_size];
    let mut buffer_r2 = vec![0u8; buffer_size];
    let mut leftover_r1: Vec<u8> = Vec::new();
    let mut leftover_r2: Vec<u8> = Vec::new();

    let pb = Arc::new(ProgressBar::new(total_reads));
    pb.set_style(
        ProgressStyle::default_bar()
            .template("[{bar:40.cyan/blue}] {pos}/{len} pairs ETA: {eta}")
            .expect("Invalid template")
            .progress_chars("#>-"),
    );

    eprintln!("[INFO] Extracting UMIs from reads:");

    let umi_len = config.umi_len;

    loop {
        let n1 = reader_r1.read(&mut buffer_r1)?;
        if n1 == 0 {
            break;
        }

        let mut chunk_r1 = Vec::with_capacity(leftover_r1.len() + n1);
        chunk_r1.extend_from_slice(&leftover_r1);
        chunk_r1.extend_from_slice(&buffer_r1[..n1]);
        leftover_r1.clear();

        let records_r1 = FastqParser::parse_records(&chunk_r1);
        if records_r1.is_empty() {
            leftover_r1 = chunk_r1;
            continue;
        }

        let needed: usize = records_r1
            .iter()
            .map(|r| {
                r.header.len() + 1 + r.sequence.len() + 1 + r.plus.len() + 1 + r.quality.len() + 1
            })
            .sum();

        let mut chunk_r2 = Vec::with_capacity(leftover_r2.len());
        chunk_r2.extend_from_slice(&leftover_r2);
        leftover_r2.clear();

        while chunk_r2.len() < needed {
            let n2 = reader_r2.read(&mut buffer_r2)?;
            if n2 == 0 {
                break;
            }
            chunk_r2.extend_from_slice(&buffer_r2[..n2]);
        }

        let records_r2 = FastqParser::parse_records(&chunk_r2);
        let min_len = records_r1.len().min(records_r2.len());

        if min_len == 0 {
            leftover_r1 = chunk_r1;
            leftover_r2 = chunk_r2;
            continue;
        }

        let start_idx = processed.load(Ordering::Relaxed) as usize;

        let pairs: Vec<_> = records_r1
            .into_iter()
            .take(min_len)
            .zip(records_r2.into_iter().take(min_len))
            .collect();

        let (batch_r1, batch_r2): (Vec<_>, Vec<_>) = pairs
            .into_par_iter()
            .enumerate()
            .map(|(i, (r1, r2))| {
                let _record_idx = start_idx + i;
                match config.umi_read {
                    UmiRead::Both => {
                        let (out_r1, umi1) = extract_umi_only(&r1, umi_len, config.umi_loc);
                        let (out_r2, umi2) = extract_umi_only(&r2, umi_len, config.umi_loc);
                        let final_umi = if umi1 == umi2 {
                            umi1
                        } else {
                            let mut combined = umi1.clone();
                            combined.push(b'_');
                            combined.extend_from_slice(&umi2);
                            combined
                        };
                        let out_r1 = add_umi_to_header(&out_r1, &final_umi);
                        let out_r2 = add_umi_to_header(&out_r2, &final_umi);
                        (out_r1.to_bytes(), out_r2.to_bytes())
                    }
                    UmiRead::Read1 => {
                        let (out_r1, umi) = extract_umi_with_umi(&r1, umi_len, config.umi_loc);
                        let out_r2 = add_umi_to_header(&r2, &umi);
                        (out_r1.to_bytes(), out_r2.to_bytes())
                    }
                    UmiRead::Read2 => {
                        let (out_r2, umi) = extract_umi_with_umi(&r2, umi_len, config.umi_loc);
                        let out_r1 = add_umi_to_header(&r1, &umi);
                        (out_r1.to_bytes(), out_r2.to_bytes())
                    }
                }
            })
            .unzip();

        let count = batch_r1.len() as u64;
        processed.fetch_add(count, Ordering::Relaxed);
        pb.set_position(processed.load(Ordering::Relaxed));

        if tx_r1.send(batch_r1).is_err() {
            break;
        }
        if tx_r2.send(batch_r2).is_err() {
            break;
        }

        let end_r1 = find_record_end(&chunk_r1, min_len);
        let end_r2 = find_record_end(&chunk_r2, min_len);
        if end_r1 < chunk_r1.len() {
            leftover_r1 = chunk_r1[end_r1..].to_vec();
        }
        if end_r2 < chunk_r2.len() {
            leftover_r2 = chunk_r2[end_r2..].to_vec();
        }
    }

    drop(tx_r1);
    drop(tx_r2);

    eprintln!("[INFO] Waiting for writers to finish...");
    writer_r1.join().expect("writer R1");
    writer_r2.join().expect("writer R2");
    dec_r1.wait()?;
    dec_r2.wait()?;

    let total = processed.load(Ordering::Relaxed);
    let elapsed = start.elapsed();
    pb.finish();

    eprintln!(
        "[INFO] Processed {} read pairs in {:.2}s ({:.0} pairs/s)",
        total,
        elapsed.as_secs_f64(),
        total as f64 / elapsed.as_secs_f64()
    );
    eprintln!("[INFO] Output files: {:?}, {:?}", output_r1, output_r2);
    eprintln!("[INFO] Done");

    Ok(total)
}

fn extract_umi_from_record(
    record: &crate::fastq::FastqRecord,
    umi_len: usize,
    umi_loc: UmiLocation,
    _record_idx: usize,
) -> Vec<u8> {
    let (new_record, _) = extract_umi_with_umi(record, umi_len, umi_loc);
    new_record.to_bytes()
}

fn extract_umi_only(
    record: &crate::fastq::FastqRecord,
    umi_len: usize,
    umi_loc: UmiLocation,
) -> (crate::fastq::FastqRecord, Vec<u8>) {
    let (new_seq, new_qual, umi) = match umi_loc {
        UmiLocation::FivePrime => {
            if record.sequence.len() <= umi_len {
                (
                    record.sequence.clone(),
                    record.quality.clone(),
                    record.sequence.clone(),
                )
            } else {
                let umi = record.sequence[..umi_len].to_vec();
                let new_seq = record.sequence[umi_len..].to_vec();
                let new_qual = record.quality[umi_len..].to_vec();
                (new_seq, new_qual, umi)
            }
        }
        UmiLocation::ThreePrime => {
            if record.sequence.len() <= umi_len {
                (
                    record.sequence.clone(),
                    record.quality.clone(),
                    record.sequence.clone(),
                )
            } else {
                let umi = record.sequence[record.sequence.len() - umi_len..].to_vec();
                let new_seq = record.sequence[..record.sequence.len() - umi_len].to_vec();
                let new_qual = record.quality[..record.quality.len() - umi_len].to_vec();
                (new_seq, new_qual, umi)
            }
        }
        UmiLocation::Both => {
            let seq_len = record.sequence.len();
            if seq_len <= umi_len * 2 {
                (
                    record.sequence.clone(),
                    record.quality.clone(),
                    record.sequence.clone(),
                )
            } else {
                let umi = format!(
                    "{}_{}",
                    String::from_utf8_lossy(&record.sequence[..umi_len]),
                    String::from_utf8_lossy(&record.sequence[seq_len - umi_len..])
                )
                .into_bytes();
                let new_seq = record.sequence[umi_len..seq_len - umi_len].to_vec();
                let new_qual = record.quality[umi_len..seq_len - umi_len].to_vec();
                (new_seq, new_qual, umi)
            }
        }
    };

    (
        crate::fastq::FastqRecord {
            header: record.header.clone(),
            sequence: new_seq,
            plus: record.plus.clone(),
            quality: new_qual,
        },
        umi,
    )
}

fn extract_umi_with_umi(
    record: &crate::fastq::FastqRecord,
    umi_len: usize,
    umi_loc: UmiLocation,
) -> (crate::fastq::FastqRecord, Vec<u8>) {
    let (new_record, umi) = extract_umi_only(record, umi_len, umi_loc);
    let new_header = add_umi_to_header_str(&new_record.header, &umi);

    (
        crate::fastq::FastqRecord {
            header: new_header,
            sequence: new_record.sequence,
            plus: new_record.plus,
            quality: new_record.quality,
        },
        umi,
    )
}

fn add_umi_to_header(record: &crate::fastq::FastqRecord, umi: &[u8]) -> crate::fastq::FastqRecord {
    let new_header = add_umi_to_header_str(&record.header, umi);
    crate::fastq::FastqRecord {
        header: new_header,
        sequence: record.sequence.clone(),
        plus: record.plus.clone(),
        quality: record.quality.clone(),
    }
}

fn add_umi_to_header_str(header: &[u8], umi: &[u8]) -> Vec<u8> {
    let header_str = String::from_utf8_lossy(header);
    let umi_str = String::from_utf8_lossy(umi);

    if header_str.contains(':') {
        let parts: Vec<&str> = header_str.splitn(2, ' ').collect();
        if parts.len() == 2 {
            format!("{}:{} {}", parts[0], umi_str, parts[1]).into_bytes()
        } else {
            format!("{}:{}", header_str, umi_str).into_bytes()
        }
    } else {
        format!("{}:{}", header_str, umi_str).into_bytes()
    }
}

fn find_record_end(data: &[u8], num_records: usize) -> usize {
    let mut pos = 0;
    let mut count = 0;
    while pos < data.len() && count < num_records {
        for _ in 0..4 {
            if pos >= data.len() {
                return data.len();
            }
            while pos < data.len() && data[pos] != b'\n' {
                pos += 1;
            }
            pos += 1;
        }
        count += 1;
    }
    pos
}
