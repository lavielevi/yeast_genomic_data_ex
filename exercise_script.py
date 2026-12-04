import pandas as pd
import numpy as np
import re

# Paths
EXCEL_IN = "./data/yeast_parameters_table.xls"
EXCEL_OUT = "./yeast_parameters_table_with_5utr.xlsx"
ORF_FASTA = "./data/orf_genomic.fasta"
CHR_FNA = "./data/GCF_000146045.2_R64_genomic.fna"

REFSEQ_TO_CHR = {
    "NC_001133.9" : "chrI",
    "NC_001134.8" : "chII",
    "NC_001135.5" : "chrIII",
    "NC_001136.10" : "chrIV",
    "NC_001137.3" : "chrV",
    "NC_001138.5" : "chrVI",
    "NC_001139.9" : "chrVII",
    "NC_001140.6" : "chrVIII",
    "NC_001141.2" : "chrIX",
    "NC_001142.9" : "chrX",
    "NC_001143.9" : "chrXI",
    "NC_001144.5" : "chrXII",
    "NC_001145.3": "chrXIII",
    "NC_001146.8" : "chrXIV",
    "NC_001147.6" : "chrXV",
    "NC_001148.4" : "chrXVI",
    "NC_001224.1" : "chrmt"
}

COMPLEMENT = str.maketrans("ACTGNactgn", "TGACNtgacn")

def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]

def read_fasta(path):
    records ={}
    curr_id = None
    chunks = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if curr_id is not None:
                    records[curr_id] = "".join(chunks).upper()
                curr_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if curr_id is not None:
            records[curr_id] = "".join(chunks).upper()
    return records

def normalize_chr_label(raw_chr):
    token = raw_chr.strip()
    if token in REFSEQ_TO_CHR:
        return REFSEQ_TO_CHR[token]
    roman_map = {
        "1": "chrI", "I": "chrI",
        "2": "chrII", "II": "chrII",
        "3": "chrIII", "III": "chrIII",
        "4": "chrIV", "IV": "chrIV",
        "5": "chrV", "V": "chrV",
        "6": "chrVI", "VI": "chrVI",
        "7": "chrVII", "VII": "chrVII",
        "8": "chrVIII", "VIII": "chrVIII",
        "9": "chrIX", "IX": "chrIX",
        "10": "chrX", "X": "chrX",
        "11": "chrXI", "XI": "chrXI",
        "12": "chrXII", "XII": "chrXII",
        "13": "chrXIII", "XIII": "chrXIII",
        "14": "chrXIV", "XIV": "chrXIV",
        "15": "chrXV", "XV": "chrXV",
        "16": "chrXVI", "XVI": "chrXVI",
        "MT": "chrmt", "MITO": "chrmt", "CHRM": "chrmt",
    }
    cleaned = re.sub(r"^chr", "", token, flags=re.IGNORECASE).strip().upper()
    return roman_map.get(cleaned, token)

def parse_orf_coordinates(orf_fasta_path):
    coords = {}
    with open(orf_fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            orf_id = header.split()[0]

            m = re.search(
                r"Chr\s+([IVX]+|Mito|[0-9]+)\s+from\s+(\d+)\s*-\s*(\d+)(.*)",
                header,
                flags=re.IGNORECASE,
            )
            if not m:
                continue
            chrom = normalize_chr_label(m.group(1))
            c1 = int(m.group(2))
            c2 = int(m.group(3))
            tail = m.group(4).lower()

            is_rev= ("reverse complement" in tail) or (c1 > c2)
            start_1 = min(c1, c2)
            end_1 = max(c1, c2)
            strand ="C" if is_rev else "W"
            coords[orf_id] = (chrom, start_1, end_1, strand)
    return coords
       
def extract_5utr_50(chrom_seq, start_1, end_1, strand, length = 50):
    if strand == "W":
        end_index = start_1 - 1
        start_index = max(0, end_index - length)
        return chrom_seq[start_index:end_index]
    else:
        start_index = end_1
        end_index = min(len(chrom_seq), start_index + length)
        return revcomp(chrom_seq[start_index:end_index])


# Load chromosome sequences and map headers
raw_chroms = read_fasta(CHR_FNA)
chrom_seqs = {}
for header, seq in raw_chroms.items():
    acc = header.split()[0]
    chrom_seqs[normalize_chr_label(acc)] = seq

orf_coords = parse_orf_coordinates(ORF_FASTA)
utr_50_map = {}
for orf_id, (chrom, start_1, end_1, strand) in orf_coords.items():
    seq = chrom_seqs.get(chrom)
    if seq:
        utr_50_map[orf_id] = extract_5utr_50(seq, start_1, end_1, strand, length=50)

df = pd.read_excel(EXCEL_IN, sheet_name="yeast_parameters_table")
df.columns = df.columns.str.strip()
df["UTR_50"] = df["ORF"].map(utr_50_map)

print("rows total:", len(df))
print("rows with UTR_50 extracted:", df["UTR_50"].notna().sum())
print("extract 50 nt count:", (df["UTR_50"].dropna().str.len()==50).sum())
print(df[["ORF", "Name", "UTR_50"]].head(10))

df.to_excel(EXCEL_OUT, index=False)