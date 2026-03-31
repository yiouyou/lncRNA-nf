#!/usr/bin/env python3
"""
Merge coding potential results from 5 tools, apply majority voting,
exclude Pfam-positive transcripts, and generate UpSet plot.

Voting rule: transcript is classified as lncRNA if ≥ min_vote tools
call it "noncoding" AND it has no Pfam protein domain hits.
"""

import argparse
import sys
import pandas as pd


def parse_cpat(path):
    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return pd.DataFrame(columns=["transcript_id", "cpat_score"])
    id_col = [c for c in df.columns if "id" in c.lower() or "seq" in c.lower()][0]
    score_col = [c for c in df.columns if "prob" in c.lower() or "score" in c.lower()
                 or "coding" in c.lower()][0]
    result = df[[id_col, score_col]].copy()
    result.columns = ["transcript_id", "cpat_score"]
    result["transcript_id"] = result["transcript_id"].str.split().str[0]
    return result


def parse_cpc2(path):
    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return pd.DataFrame(columns=["transcript_id", "cpc2_label"])
    id_col = df.columns[0]
    label_col = [c for c in df.columns if "label" in c.lower()][0]
    result = df[[id_col, label_col]].copy()
    result.columns = ["transcript_id", "cpc2_label"]
    result["transcript_id"] = result["transcript_id"].str.split().str[0]
    return result


def parse_feelnc(path):
    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return pd.DataFrame(columns=["transcript_id", "feelnc_label"])
    return df[["transcript_id", "feelnc_label"]]


def parse_lncfinder(path):
    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return pd.DataFrame(columns=["transcript_id", "lncfinder_label"])
    return df[["transcript_id", "lncfinder_label"]]


def parse_plek(path):
    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return pd.DataFrame(columns=["transcript_id", "plek_label"])
    return df[["transcript_id", "plek_label"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpat", required=True)
    parser.add_argument("--cpc2", required=True)
    parser.add_argument("--feelnc", required=True)
    parser.add_argument("--lncfinder", required=True)
    parser.add_argument("--plek", required=True)
    parser.add_argument("--pfam_excluded", required=True)
    parser.add_argument("--min_vote", type=int, default=3)
    parser.add_argument("--output", default="voting_results.tsv")
    parser.add_argument("--output_ids", default="confirmed_lncrna_ids.txt")
    parser.add_argument("--output_upset", default="upset_plot.pdf")
    parser.add_argument("--output_summary", default="voting_summary.tsv")
    args = parser.parse_args()

    cpat = parse_cpat(args.cpat)
    cpc2 = parse_cpc2(args.cpc2)
    feelnc = parse_feelnc(args.feelnc)
    lncfinder = parse_lncfinder(args.lncfinder)
    plek = parse_plek(args.plek)

    merged = cpat.copy()
    for df in [cpc2, feelnc, lncfinder, plek]:
        merged = merged.merge(df, on="transcript_id", how="outer")

    # Determine noncoding calls per tool
    # CPAT: lower score = more likely noncoding (default cutoff varies by species)
    # For now, use 0.5 as generic threshold; species-specific models have built-in cutoffs
    merged["cpat_noncoding"] = merged["cpat_score"] < 0.5
    merged["cpc2_noncoding"] = merged["cpc2_label"].str.lower() == "noncoding"
    merged["feelnc_noncoding"] = merged["feelnc_label"].str.lower() == "noncoding"
    merged["lncfinder_noncoding"] = merged["lncfinder_label"].str.lower() == "noncoding"
    merged["plek_noncoding"] = merged["plek_label"].str.lower().str.contains("non", na=False)

    tool_cols = ["cpat_noncoding", "cpc2_noncoding", "feelnc_noncoding",
                 "lncfinder_noncoding", "plek_noncoding"]
    merged["noncoding_votes"] = merged[tool_cols].sum(axis=1)
    merged["pass_voting"] = merged["noncoding_votes"] >= args.min_vote

    # Pfam exclusion
    pfam_ids = set()
    with open(args.pfam_excluded) as f:
        for line in f:
            pfam_ids.add(line.strip().split()[0])
    merged["has_pfam"] = merged["transcript_id"].isin(pfam_ids)
    merged["is_lncrna"] = merged["pass_voting"] & ~merged["has_pfam"]

    merged.to_csv(args.output, sep="\t", index=False)

    lncrna_ids = merged[merged["is_lncrna"]]["transcript_id"]
    lncrna_ids.to_csv(args.output_ids, index=False, header=False)

    # Summary
    summary_data = {
        "total_candidates": [len(merged)],
        "cpat_noncoding": [merged["cpat_noncoding"].sum()],
        "cpc2_noncoding": [merged["cpc2_noncoding"].sum()],
        "feelnc_noncoding": [merged["feelnc_noncoding"].sum()],
        "lncfinder_noncoding": [merged["lncfinder_noncoding"].sum()],
        "plek_noncoding": [merged["plek_noncoding"].sum()],
        f"pass_voting_ge{args.min_vote}": [merged["pass_voting"].sum()],
        "pfam_excluded": [merged["has_pfam"].sum()],
        "confirmed_lncrna": [merged["is_lncrna"].sum()],
    }
    pd.DataFrame(summary_data).to_csv(args.output_summary, sep="\t", index=False)

    # UpSet plot
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from upsetplot import UpSet, from_memberships

        memberships = []
        for _, row in merged.iterrows():
            tools = [name.replace("_noncoding", "")
                     for name in tool_cols if row[name]]
            if tools:
                memberships.append(tools)
        if memberships:
            upset_data = from_memberships(memberships)
            fig = plt.figure(figsize=(12, 6))
            UpSet(upset_data, show_counts=True).plot(fig=fig)
            fig.suptitle(f"Coding Potential Voting (min_vote={args.min_vote})")
            fig.savefig(args.output_upset, bbox_inches="tight")
            plt.close()
        else:
            _empty_plot(args.output_upset)
    except ImportError:
        _empty_plot(args.output_upset)

    print(f"Confirmed lncRNAs: {merged['is_lncrna'].sum()} / {len(merged)}", file=sys.stderr)


def _empty_plot(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots()
    ax.text(0.5, 0.5, "UpSet plot unavailable", ha="center", va="center")
    ax.set_axis_off()
    fig.savefig(path)
    plt.close()


if __name__ == "__main__":
    main()
