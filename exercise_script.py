import pandas as pd
import numpy as np
import re
import matplotlib.pyplot as plt
from scipy.stats import pearsonr

# Paths
EXCEL_IN = "./data/yeast_parameters_table.xls"
EXCEL_OUT_50 = "./yeast_parameters_table_with_5utr_50.xlsx"
EXCEL_OUT_90 = "./yeast_parameters_table_with_5utr_90.xlsx"
ORF_FASTA = "./data/orf_genomic.fasta"
CHR_FNA = "./data/GCF_000146045.2_R64_genomic.fna"

REFSEQ_TO_CHR = {
    "NC_001133.9" : "chrI",
    "NC_001134.8" : "chrII",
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

# --------------------------------------- Generate xlsx with 5 UTR Data --------------------------------------- #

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
       
def extract_5utr(chrom_seq, start_1, end_1, strand, length = 50):
    if strand == "W":
        end_index = start_1 - 1
        start_index = max(0, end_index - length)
        return chrom_seq[start_index:end_index]
    else:
        start_index = end_1
        end_index = min(len(chrom_seq), start_index + length)
        return revcomp(chrom_seq[start_index:end_index])

def generate_xls_with_5utr_data(utr_length):
    # Load chromosome sequences and map headers
    raw_chroms = read_fasta(CHR_FNA)
    chrom_seqs = {}
    for header, seq in raw_chroms.items():
        acc = header.split()[0]
        chrom_seqs[normalize_chr_label(acc)] = seq

    orf_coords = parse_orf_coordinates(ORF_FASTA)
    utr_map = {}
    for orf_id, (chrom, start_1, end_1, strand) in orf_coords.items():
        seq = chrom_seqs.get(chrom)
        if seq:
            utr_map[orf_id] = extract_5utr(seq, start_1, end_1, strand, length=utr_length)

    df = pd.read_excel(EXCEL_IN, sheet_name="yeast_parameters_table")
    df.columns = df.columns.str.strip()
    df = df.rename(columns={"ORF": "ORF_ID", "ORF.1": "CDS"})

    df[f"UTR_{utr_length}"] = df["ORF_ID"].map(utr_map)

    print("rows total:", len(df))
    print(f"rows with UTR_{utr_length} extracted:", df[f"UTR_{utr_length}"].notna().sum())
    print(f"extract {utr_length} nt count:", (df[f"UTR_{utr_length}"].dropna().str.len()==utr_length).sum())
    print(df[["ORF_ID", "Name", f"UTR_{utr_length}"]].head(10))

    if utr_length == 50:
        df.to_excel(EXCEL_OUT_50, index=False)
    elif utr_length == 90:
        df.to_excel(EXCEL_OUT_90, index=False)
    return df

# --------------------------------------- Recreate Figure 1 --------------------------------------- #

NUCLEOTIDES = ["A", "C", "T", "G"]
CONTEXT_POSITIONS = [-6, -5, -4, -3, -2, -1, 1, 2, 3]

def extract_context_9mer(utr_seq, orf_seq):
    if not isinstance(utr_seq, str) or not isinstance(orf_seq, str):
        return None
    utr = utr_seq.strip().upper()
    orf = orf_seq.strip().upper()
    if len(utr) < 6 or len(orf) < 6 or not orf.startswith("ATG"):
        return None
    window = utr[-6:] + orf[3:6]
    return window if all(b in NUCLEOTIDES for b in window) else None

def build_pssm(windows, psuedocount=1e-6):
    counts = pd.DataFrame(0.0, index=NUCLEOTIDES, columns=CONTEXT_POSITIONS)
    for w in windows:
        for i, pos in enumerate(CONTEXT_POSITIONS):
            counts.loc[w[i], pos] += 1
    smoothed = counts + psuedocount
    return smoothed.div(smoothed.sum(axis=0), axis=1)

def score_window_log_sum(window, pssm):
    return sum(float(np.log(pssm.loc[window[i], pos])) for i, pos in enumerate(CONTEXT_POSITIONS))

def plot_pssm_stacked_bar(pssm, title, ax):
    plot_order = ["C", "A", "T", "G"]
    colors = {"C" : "blue", "A" : "yellow", "T" : "magenta", "G" : "green"}
    x = np.arange(len(CONTEXT_POSITIONS))
    bottom = np.zeros(len(CONTEXT_POSITIONS))
    for nt in plot_order:
        vals = pssm.loc[nt, CONTEXT_POSITIONS].to_numpy(dtype=float)
        ax.bar(x, vals, bottom=bottom, width=0.72, color=colors[nt], label=nt)
        bottom += vals
    ax.set_xticks(x)
    ax.set_xticklabels([str(p) for p in CONTEXT_POSITIONS])
    ax.set_ylim(0,1.0)
    ax.set_ylabel("Nucleotide Frequency")
    ax.set_title(title)
    ax.legend(title="Base", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)

def recreate_figure_1(df, random_seed=42, out_img="fig1.png"):
    work = df.copy()
    work["context_9mer"] = [
        extract_context_9mer(u, o) for u, o in zip(work["UTR_50"], work["CDS"])
    ]
    valid = work.dropna(subset=["context_9mer"]).copy()
    valid_expr = valid.dropna(subset=["PA1"]).copy()

    top_4_cutoff = valid_expr["PA1"].quantile(0.96)
    top_4_idx = valid_expr[valid_expr["PA1"] >= top_4_cutoff].index.to_numpy()

    rng = np.random.default_rng(random_seed)
    n_train = max(1, len(top_4_idx) // 2)
    train_idx = rng.choice(top_4_idx, size=n_train, replace=False)
    
    pssm_train = build_pssm(valid.loc[train_idx, "context_9mer"].tolist())
    pssm_all = build_pssm(valid["context_9mer"].tolist())
    pssm_high = build_pssm(valid.loc[top_4_idx, "context_9mer"].tolist())

    test_df = valid.drop(index=train_idx).copy()
    test_df["context_score"] = [
        score_window_log_sum(w, pssm_train) for w in test_df["context_9mer"]
    ]

    fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))

    # Panel 1A: All genes PSSM
    plot_pssm_stacked_bar(pssm_all, "S. cerevisiae PSSM — All Genes", axes[0])

    # Panel 1B: Highly expressed genes PSSM (selected by PA1)
    plot_pssm_stacked_bar(pssm_high, "S. cerevisiae PSSM — High PA1", axes[1])

    # Panel 1D: Context Score vs. log10(PA1)
    sub = test_df.dropna(subset=["PA1", "context_score"]).copy()
    sub = sub[sub["PA1"] > 0].copy()
    sub["log10_pa1"] = np.log10(sub["PA1"])

    r_val, p_val = pearsonr(sub["log10_pa1"], sub["context_score"])
    axes[2].scatter(sub["log10_pa1"], sub["context_score"], s=10, alpha=0.45)
    slope, intercept = np.polyfit(sub["log10_pa1"], sub["context_score"], 1)
    x_vals = np.linspace(sub["log10_pa1"].min(), sub["log10_pa1"].max(), 200)
    axes[2].plot(x_vals, slope * x_vals + intercept, color="red", linewidth=1.8)
    axes[2].set_xlabel("log10(PA1)")
    axes[2].set_ylabel("ATG Context Score")
    axes[2].set_title(f"Context Score vs. log10(PA1) (r={r_val:.2f}, p={p_val:.2e})")

    plt.tight_layout()
    plt.savefig(out_img, dpi=300)
    plt.show()

# --------------------------------------- Recreate Figure 3 (Row 1) --------------------------------------- #

def load_table_s4_utr_lengths(path="./data/TableS4.xls"):
    xls = pd.ExcelFile(path)
    sheet = "Sheet1" if "Sheet1" in xls.sheet_names else xls.sheet_names[0]
    raw = pd.read_excel(xls, sheet_name=sheet, header=None)

    df = raw.iloc[3:].copy()
    df.columns = raw.iloc[2].tolist()
    df["utr_len"] = pd.to_numeric(df["5'-UTR_length"], errors="coerce")

    valid = df.dropna(subset=["Name", "utr_len"]).copy()
    valid["utr_len"] = valid["utr_len"].astype(int)
    valid = valid[valid["utr_len"] > 0].drop_duplicates(subset=["Name"])
    return dict(zip(valid["Name"].astype(str).str.strip(), valid["utr_len"]))

def recreate_figure_3_row1(df_90, utr_lengths, out_img="fig3_row1.png"):
    positions = np.arange(-90, 91)
    counts = {f: np.zeros(len(positions), dtype=float) for f in (0, 1, 2)}
    pos_to_idx = {int(p): i for i, p in enumerate(positions)}

    n_genes_with_utr = 0

    for _, row in df_90.iterrows():
        orf_id = str(row["ORF_ID"]).strip()
        if orf_id not in utr_lengths:
            continue
        utr_90 = row.get("UTR_90")
        cds = row.get("CDS")
        if not isinstance(utr_90, str) or not isinstance(cds, str):
            continue
        utr_90 = utr_90.strip().upper()
        cds = cds.strip().upper()
        if len(utr_90) < 90 or len(cds) < 91:
            continue

        n_genes_with_utr += 1
        l_utr = utr_lengths[orf_id]

        bases = {}
        for p in range(-90, 91):
            if p < 0:
                bases[p] = None if abs(p) > l_utr else utr_90[p]
            else:
                bases[p] = cds[p]

        for p in range(-90, 89):
            b0, b1, b2 = bases.get(p), bases.get(p + 1), bases.get(p + 2)
            if b0 == "A" and b1 == "T" and b2 == "G":
                frame = p % 3
                counts[frame][pos_to_idx[p]] += 1

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5), sharex=True)
    fig.suptitle("S. cerevisiae — ATG Counts by Frame (-90 to +90 nt)", fontsize=12)

    ln_genes = float(np.log(max(n_genes_with_utr, 1)))

    for frame in (0, 1, 2):
        ax = axes[frame]
        y = counts[frame].copy()
        if frame == 0:
            y_plot = np.where(y > 0, np.log(np.maximum(y, 1e-12)), 0.0)
            y_plot[pos_to_idx[0]] = ln_genes
            ax.bar(positions, y_plot, width=0.8)
            ax.set_ylabel("ln(Number of ATGs)")
        else:
            ax.bar(positions, y, width=0.8)
            ax.set_ylabel("Number of ATGs")

        ax.axvline(0, color="black", linestyle="--", linewidth=1)
        ax.set_title(f"Frame{frame}")
        ax.set_xlabel("Distance from the beginning of the ORF [nt]")
        ax.set_xticks(np.arange(-90, 91, 15))

    plt.tight_layout()
    plt.savefig(out_img, dpi=300)
    plt.show()

if __name__ == "__main__":
    df_50 = generate_xls_with_5utr_data(50)
    df_90 = generate_xls_with_5utr_data(90)
    # recreate_figure_1(df_50)

    utr_lengths = load_table_s4_utr_lengths()
    recreate_figure_3_row1(df_90, utr_lengths)