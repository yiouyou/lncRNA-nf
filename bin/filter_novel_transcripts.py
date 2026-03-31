#!/usr/bin/env python3
"""
Filter novel transcript candidates from GffCompare annotated GTF.

Selection criteria:
  - Class codes: u (intergenic), i (intronic), o (overlap), x (antisense)
  - Transcript length >= min_length (default: 200 nt)
  - Exon count >= min_exons (default: 2)

Extracts FASTA sequences using the reference genome.
"""

import argparse
import re
import sys
from collections import defaultdict


def parse_gtf_attributes(attr_str):
    attrs = {}
    for match in re.finditer(r'(\w+)\s+"([^"]*)"', attr_str):
        attrs[match.group(1)] = match.group(2)
    return attrs


def parse_gtf(gtf_path):
    transcripts = defaultdict(lambda: {
        "chrom": None, "strand": None, "exons": [],
        "attrs": {}, "lines": []
    })

    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue

            feature = fields[2]
            attrs = parse_gtf_attributes(fields[8])
            tx_id = attrs.get("transcript_id")
            if not tx_id:
                continue

            if feature == "transcript":
                transcripts[tx_id]["chrom"] = fields[0]
                transcripts[tx_id]["strand"] = fields[6]
                transcripts[tx_id]["attrs"] = attrs
                transcripts[tx_id]["lines"].append(line.strip())
            elif feature == "exon":
                start, end = int(fields[3]), int(fields[4])
                transcripts[tx_id]["exons"].append((start, end))
                transcripts[tx_id]["lines"].append(line.strip())

    return transcripts


def extract_sequence(genome_dict, chrom, exons, strand):
    if chrom not in genome_dict:
        return None
    seq_parts = []
    for start, end in sorted(exons):
        seq_parts.append(genome_dict[chrom][start - 1:end])
    seq = "".join(seq_parts)
    if strand == "-":
        complement = str.maketrans("ATCGatcgNn", "TAGCtagcNn")
        seq = seq.translate(complement)[::-1]
    return seq


def load_genome_fasta(fasta_path):
    genome = {}
    current_chrom = None
    seq_parts = []
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_chrom:
                    genome[current_chrom] = "".join(seq_parts)
                current_chrom = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)
    if current_chrom:
        genome[current_chrom] = "".join(seq_parts)
    return genome


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--class_codes", default="u,i,o,x")
    parser.add_argument("--min_length", type=int, default=200)
    parser.add_argument("--min_exons", type=int, default=2)
    parser.add_argument("--output_gtf", default="novel_candidates.gtf")
    parser.add_argument("--output_fasta", default="novel_candidates.fa")
    parser.add_argument("--output_stats", default="filter_stats.tsv")
    args = parser.parse_args()

    valid_codes = set(args.class_codes.split(","))
    transcripts = parse_gtf(args.gtf)

    print(f"Total transcripts in GTF: {len(transcripts)}", file=sys.stderr)

    genome = load_genome_fasta(args.genome)

    stats = {"total": len(transcripts), "pass_class_code": 0,
             "pass_length": 0, "pass_exons": 0, "final": 0}

    passed = {}
    for tx_id, tx in transcripts.items():
        class_code = tx["attrs"].get("class_code", "")
        if class_code not in valid_codes:
            continue
        stats["pass_class_code"] += 1

        tx_length = sum(end - start + 1 for start, end in tx["exons"])
        if tx_length < args.min_length:
            continue
        stats["pass_length"] += 1

        if len(tx["exons"]) < args.min_exons:
            continue
        stats["pass_exons"] += 1

        seq = extract_sequence(genome, tx["chrom"], tx["exons"], tx["strand"])
        if not seq:
            continue

        passed[tx_id] = (tx, seq, tx_length)
        stats["final"] += 1

    with open(args.output_gtf, "w") as f:
        for tx_id, (tx, _, _) in passed.items():
            for line in tx["lines"]:
                f.write(line + "\n")

    with open(args.output_fasta, "w") as f:
        for tx_id, (tx, seq, tx_length) in passed.items():
            class_code = tx["attrs"].get("class_code", "?")
            f.write(f">{tx_id} class={class_code} len={tx_length} "
                    f"loc={tx['chrom']}:{tx['strand']}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")

    with open(args.output_stats, "w") as f:
        f.write("filter_step\tcount\n")
        for step, count in stats.items():
            f.write(f"{step}\t{count}\n")

    print(f"Novel candidates: {stats['final']} / {stats['total']}", file=sys.stderr)


if __name__ == "__main__":
    main()
