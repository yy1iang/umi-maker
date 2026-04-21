# umi-maker

A tool for manipulating UMI (Unique Molecular Identifier) tags in FASTQ files.

## Installation

```bash
git clone https://github.com/yy1iang/umi-maker.git
cd umi-maker
cargo build --release
```

The binary will be at `target/release/umi-maker`.

## Usage

```
umi-maker <COMMAND>

Commands:
  add      Add artificial UMI tags to FASTQ sequences
  extract  Extract UMI from sequences and add to headers
  help     Print this message or the help of the given subcommand(s)
```

### Add Mode

```
umi-maker add [OPTIONS] --input-r1 <INPUT_R1> --output-r1 <OUTPUT_R1> --umi-len <UMI_LEN>

Options:
  -i, --input-r1 <INPUT_R1>    Input R1 FASTQ file (gzipped)
  -I, --input-r2 <INPUT_R2>    Input R2 FASTQ file for paired-end
  -o, --output-r1 <OUTPUT_R1>  Output R1 FASTQ file (gzipped)
  -O, --output-r2 <OUTPUT_R2>  Output R2 FASTQ file for paired-end
      --umi-len <UMI_LEN>      UMI length in base pairs
      --umi-loc <UMI_LOC>      UMI position: 5_prime, 3_prime, both [default: 5_prime]
      --umi-read <UMI_READ>    Which read to process: read_1, read_2, both [default: both]
      --umi-num <UMI_NUM>      Limit number of unique UMIs in panel
      --seed <SEED>            Random seed for reproducible UMI generation [default: 42]
  -t, --threads <THREADS>      Number of threads [default: 1]
  -m, --memory <MEMORY>        Memory limit in MB [default: 4096]
```

### Extract Mode

```
umi-maker extract [OPTIONS] --input-r1 <INPUT_R1> --output-r1 <OUTPUT_R1> --umi-len <UMI_LEN>

Options:
  -i, --input-r1 <INPUT_R1>    Input R1 FASTQ file (gzipped)
  -I, --input-r2 <INPUT_R2>    Input R2 FASTQ file for paired-end
  -o, --output-r1 <OUTPUT_R1>  Output R1 FASTQ file (gzipped)
  -O, --output-r2 <OUTPUT_R2>  Output R2 FASTQ file for paired-end
      --umi-len <UMI_LEN>      UMI length in base pairs
      --umi-loc <UMI_LOC>      UMI position: 5_prime, 3_prime, both [default: 5_prime]
      --umi-read <UMI_READ>    Which read to process: read_1, read_2, both [default: both]
  -t, --threads <THREADS>      Number of threads [default: 1]
  -m, --memory <MEMORY>        Memory limit in MB [default: 4096]
```

## Examples

### Add UMIs

```bash
# Single-end
umi-maker add -i input.fq.gz -o output.fq.gz --umi-len 6

# Paired-end
umi-maker add -i R1.fq.gz -I R2.fq.gz -o R1_umi.fq.gz -O R2_umi.fq.gz --umi-len 10

# With UMI panel (limited unique UMIs)
umi-maker add -i input.fq.gz -o output.fq.gz --umi-len 6 --umi-num 96

# Reproducible UMIs
umi-maker add -i input.fq.gz -o output.fq.gz --umi-len 6 --seed 12345

# Multi-threaded
umi-maker add -i R1.fq.gz -I R2.fq.gz -o R1_umi.fq.gz -O R2_umi.fq.gz --umi-len 6 -t 30 -m 16384
```

### Extract UMIs

```bash
# Single-end
umi-maker extract -i input.fq.gz -o output.fq.gz --umi-len 6

# Paired-end (UMI from R1 only)
umi-maker extract -i R1_umi.fq.gz -I R2_umi.fq.gz -o R1_trim.fq.gz -O R2_trim.fq.gz --umi-len 10 --umi-read read_1

# Paired-end (UMI from both reads)
umi-maker extract -i R1_umi.fq.gz -I R2_umi.fq.gz -o R1_trim.fq.gz -O R2_trim.fq.gz --umi-len 10 --umi-read both
```

## Output Format

### Add Mode

UMIs added to sequences with quality 'J' (Phred 41):

```
@A00133:1462:HMT2JDSXF:1:1101:1181:1000 1:N:0:CGCATGAT+AAGCCTGA
GCGTTTGATACCTCAGGCACAGAGGACAGTGCCAACGATGAAAAGATTCTCGAAAAGGAAAAAGAGCTTTTCAATGAATATATCGCCGGCTTCGGTCTTACCGAGAGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGCATGATATCTCGTTT
+
JJJJJJFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F,FFFF:FFFF:FFF::FFFFFF:FFFFFFFFFFFFFF,::FFFFFF:FFFF,FFFFFFFFFFFFF:FFFF:FFFFFFFFF,FFFFFFFFFFF,F
```

### Extract Mode

UMIs trimmed from sequences and added to headers:

**Single-end or `--umi-read read_1`:**
```
R1: @...:1000:GCGTTT 1:N:0:...
```

**Paired-end `--umi-read read_1`:** Same UMI in both headers:
```
R1: @...:1000:GCGTTT 1:N:0:...
R2: @...:1000:GCGTTT 2:N:0:...
```

**Paired-end `--umi-read both`:** UMIs from both reads:
- Identical UMIs: `GCGTTT`
- Different UMIs: `GCGTTT_AAAACC`

```
R1: @...:1000:GCGTTT_AAAACC 1:N:0:...
R2: @...:1000:GCGTTT_AAAACC 2:N:0:...
```

## License

MIT License
