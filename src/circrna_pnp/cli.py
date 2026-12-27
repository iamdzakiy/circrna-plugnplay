from __future__ import annotations
import argparse
import json
from .rubric_v21 import evaluate_construct, load_antigen_library, reverse_translate


def main() -> None:
    parser = argparse.ArgumentParser(description="CLI Platform circRNA Plug-and-Play (Rubrik v2.1)")
    parser.add_argument("--batch-all", action="store_true", help="Evaluasi seluruh pustaka antigen sekaligus")
    parser.add_argument("--name", default="Custom_Antigen", help="Nama antigen")
    parser.add_argument("--dna", help="Sekuens ORF DNA (ATG...Stop)")
    parser.add_argument("--protein", help="Sekuens protein (otomatis reverse-translate)")
    args = parser.parse_args()

    if args.batch_all:
        lib = load_antigen_library()
        rows = []
        for item in lib:
            orf = item["sequence"] if item["seq_type"] == "DNA" else reverse_translate(item["sequence"])
            r = evaluate_construct(item["id"], orf)
            rows.append({
                "id": item["id"],
                "verdict": r.verdict,
                "score": r.composite_score,
                "circle_len": r.circle_len,
                "failed_gates": r.failed_gates,
            })
        print(json.dumps(rows, indent=2))
        return

    if not args.dna and not args.protein:
        parser.error("Berikan --dna, --protein, atau --batch-all")

    orf = args.dna if args.dna else reverse_translate(args.protein)
    res = evaluate_construct(args.name, orf)
    print(json.dumps({
        "antigen": res.antigen_name,
        "verdict": res.verdict,
        "composite_score": res.composite_score,
        "circle_len": res.circle_len,
        "sha256_lock": res.sha256_lock,
        "failed_gates": res.failed_gates,
        "subscores": res.subscores,
    }, indent=2))


if __name__ == "__main__":
    main()
