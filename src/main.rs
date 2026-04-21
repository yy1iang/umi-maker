mod extract;
mod fastq;
mod processor;
mod umi;

use clap::{Parser, Subcommand};
use processor::{UmiLocation, UmiRead};
use rayon::ThreadPoolBuilder;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(name = "umi-maker")]
#[command(about = "Manipulate UMI tags in FASTQ files")]
struct Args {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand, Debug)]
enum Commands {
    #[command(about = "Add artificial UMI tags to FASTQ sequences")]
    Add(AddArgs),
    #[command(about = "Extract UMI from sequences and add to headers")]
    Extract(ExtractArgs),
}

#[derive(Parser, Debug)]
struct AddArgs {
    #[arg(short = 'i', long, required = true)]
    input_r1: PathBuf,

    #[arg(short = 'I', long)]
    input_r2: Option<PathBuf>,

    #[arg(short = 'o', long, required = true)]
    output_r1: PathBuf,

    #[arg(short = 'O', long)]
    output_r2: Option<PathBuf>,

    #[arg(long, required = true)]
    umi_len: usize,

    #[arg(long, value_enum, default_value = "5_prime")]
    umi_loc: UmiLocationArg,

    #[arg(long, value_enum, default_value = "both")]
    umi_read: UmiReadArg,

    #[arg(long)]
    umi_num: Option<usize>,

    #[arg(short = 't', long, default_value = "1")]
    threads: usize,

    #[arg(short = 'm', long, default_value = "4096")]
    memory: usize,

    #[arg(long, default_value = "42")]
    seed: u64,
}

#[derive(Parser, Debug)]
struct ExtractArgs {
    #[arg(short = 'i', long, required = true)]
    input_r1: PathBuf,

    #[arg(short = 'I', long)]
    input_r2: Option<PathBuf>,

    #[arg(short = 'o', long, required = true)]
    output_r1: PathBuf,

    #[arg(short = 'O', long)]
    output_r2: Option<PathBuf>,

    #[arg(long, required = true)]
    umi_len: usize,

    #[arg(long, value_enum, default_value = "5_prime")]
    umi_loc: UmiLocationArg,

    #[arg(long, value_enum, default_value = "both")]
    umi_read: UmiReadArg,

    #[arg(short = 't', long, default_value = "1")]
    threads: usize,

    #[arg(short = 'm', long, default_value = "4096")]
    memory: usize,
}

#[derive(clap::ValueEnum, Debug, Clone)]
enum UmiLocationArg {
    #[value(name = "5_prime")]
    FivePrime,
    #[value(name = "3_prime")]
    ThreePrime,
    Both,
}

impl From<UmiLocationArg> for UmiLocation {
    fn from(val: UmiLocationArg) -> Self {
        match val {
            UmiLocationArg::FivePrime => UmiLocation::FivePrime,
            UmiLocationArg::ThreePrime => UmiLocation::ThreePrime,
            UmiLocationArg::Both => UmiLocation::Both,
        }
    }
}

#[derive(clap::ValueEnum, Debug, Clone)]
enum UmiReadArg {
    #[value(name = "read_1")]
    Read1,
    #[value(name = "read_2")]
    Read2,
    Both,
}

impl From<UmiReadArg> for UmiRead {
    fn from(val: UmiReadArg) -> Self {
        match val {
            UmiReadArg::Read1 => UmiRead::Read1,
            UmiReadArg::Read2 => UmiRead::Read2,
            UmiReadArg::Both => UmiRead::Both,
        }
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();

    match args.command {
        Commands::Add(add_args) => run_add(add_args)?,
        Commands::Extract(extract_args) => run_extract(extract_args)?,
    }

    Ok(())
}

fn run_add(args: AddArgs) -> Result<(), Box<dyn std::error::Error>> {
    use processor::{process_paired_end, process_single_end, ProcessorConfig};

    if args.threads > 0 {
        ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .map_err(|e| format!("Failed to set thread pool: {}", e))?;
    }

    if !args.input_r1.exists() {
        eprintln!("[ERROR] Input R1 file not found: {:?}", args.input_r1);
        std::process::exit(1);
    }

    if let Some(ref r2) = args.input_r2 {
        if !r2.exists() {
            eprintln!("[ERROR] Input R2 file not found: {:?}", r2);
            std::process::exit(1);
        }
    }

    if args.input_r2.is_some() && args.output_r2.is_none() {
        eprintln!("[ERROR] -O (output R2) is required when -I (input R2) is provided");
        std::process::exit(1);
    }

    if args.input_r2.is_none() && args.output_r2.is_some() {
        eprintln!("[ERROR] -I (input R2) is required when -O (output R2) is provided");
        std::process::exit(1);
    }

    if args.umi_len == 0 {
        eprintln!("[ERROR] --umi-len must be a positive integer");
        std::process::exit(1);
    }

    let config = ProcessorConfig {
        umi_len: args.umi_len,
        umi_loc: args.umi_loc.into(),
        umi_read: args.umi_read.into(),
        umi_num: args.umi_num,
        threads: args.threads,
        memory: args.memory,
        seed: args.seed,
    };

    if let (Some(input_r2), Some(output_r2)) = (args.input_r2, args.output_r2) {
        process_paired_end(
            &args.input_r1,
            &input_r2,
            &args.output_r1,
            &output_r2,
            config,
        )?;
    } else {
        process_single_end(&args.input_r1, &args.output_r1, config)?;
    }

    Ok(())
}

fn run_extract(args: ExtractArgs) -> Result<(), Box<dyn std::error::Error>> {
    use extract::{extract_paired_end, extract_single_end, ExtractConfig};

    if args.threads > 0 {
        ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .map_err(|e| format!("Failed to set thread pool: {}", e))?;
    }

    if !args.input_r1.exists() {
        eprintln!("[ERROR] Input R1 file not found: {:?}", args.input_r1);
        std::process::exit(1);
    }

    if let Some(ref r2) = args.input_r2 {
        if !r2.exists() {
            eprintln!("[ERROR] Input R2 file not found: {:?}", r2);
            std::process::exit(1);
        }
    }

    if args.input_r2.is_some() && args.output_r2.is_none() {
        eprintln!("[ERROR] -O (output R2) is required when -I (input R2) is provided");
        std::process::exit(1);
    }

    if args.input_r2.is_none() && args.output_r2.is_some() {
        eprintln!("[ERROR] -I (input R2) is required when -O (output R2) is provided");
        std::process::exit(1);
    }

    if args.umi_len == 0 {
        eprintln!("[ERROR] --umi-len must be a positive integer");
        std::process::exit(1);
    }

    let config = ExtractConfig {
        umi_len: args.umi_len,
        umi_loc: args.umi_loc.into(),
        umi_read: args.umi_read.into(),
        threads: args.threads,
        memory: args.memory,
    };

    if let (Some(input_r2), Some(output_r2)) = (args.input_r2, args.output_r2) {
        extract_paired_end(
            &args.input_r1,
            &input_r2,
            &args.output_r1,
            &output_r2,
            config,
        )?;
    } else {
        extract_single_end(&args.input_r1, &args.output_r1, config)?;
    }

    Ok(())
}
