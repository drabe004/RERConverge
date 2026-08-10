#!/usr/bin/env python3

from pathlib import Path
import argparse
import re
import sys


def natural_sort_key(path: Path):
    """Sort 2 before 10 and handle names such as 2b and 3b."""
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", path.name)
    ]


def extract_unique_gene_id(filename: str) -> str:
    stem = filename.removesuffix(".treefile")
    parts = stem.split("__")

    if len(parts) < 2:
        raise ValueError(
            f"Could not extract unique gene ID from filename: {filename}"
        )

    prefix = parts[0].strip()

    if len(parts) >= 3:
        gene_identifier = parts[1].strip()
    else:
        og_match = re.match(r"(OG\d+)", parts[1])

        if not og_match:
            raise ValueError(
                f"Could not extract gene symbol or OG ID: {filename}"
            )

        gene_identifier = og_match.group(1)

    return f"{prefix}__{gene_identifier}"

def read_tree(tree_path: Path) -> str:
    """Read a tree and collapse any line wrapping into one Newick string."""
    tree = "".join(tree_path.read_text().split())

    if not tree:
        raise ValueError("File is empty")

    if not tree.startswith("("):
        raise ValueError("Tree does not begin with '('")

    if not tree.endswith(";"):
        tree += ";"

    if tree.count("(") != tree.count(")"):
        raise ValueError("Unbalanced parentheses")

    return tree


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Combine individual Newick gene trees into an "
            "RERconverge .trees file."
        )
    )

    parser.add_argument(
        "input_dir",
        type=Path,
        help="Directory containing individual .treefile files",
    )

    parser.add_argument(
        "output_file",
        type=Path,
        help="Output .trees file",
    )

    args = parser.parse_args()

    if not args.input_dir.is_dir():
        sys.exit(
            f"ERROR: Input directory does not exist: {args.input_dir}"
        )

    tree_files = sorted(
        args.input_dir.glob("*.treefile"),
        key=natural_sort_key,
    )

    if not tree_files:
        sys.exit(
            f"ERROR: No .treefile files found in {args.input_dir}"
        )

    records = []
    failed = []
    seen_ids = {}

    for tree_path in tree_files:
        try:
            unique_gene_id = extract_unique_gene_id(
                tree_path.name
            )

            tree = read_tree(tree_path)

            if unique_gene_id in seen_ids:
                raise ValueError(
                    "Duplicate unique gene ID; first seen in "
                    f"{seen_ids[unique_gene_id]}"
                )

            seen_ids[unique_gene_id] = tree_path.name

            records.append(
                (
                    unique_gene_id,
                    tree,
                )
            )

        except Exception as exc:
            failed.append(
                (
                    tree_path.name,
                    str(exc),
                )
            )

    if failed:
        print(
            "\nERROR: Some trees failed validation:",
            file=sys.stderr,
        )

        for filename, error in failed:
            print(
                f"  {filename}: {error}",
                file=sys.stderr,
            )

        sys.exit(
            "\nNo output written. "
            f"Fix the {len(failed)} failed file(s) and rerun."
        )

    args.output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with args.output_file.open("w") as output:
        for unique_gene_id, tree in records:
            output.write(
                f"{unique_gene_id}\t{tree}\n"
    )

    print(f"Input tree files: {len(tree_files)}")
    print(f"Trees written:    {len(records)}")
    print(f"Unique IDs:       {len(seen_ids)}")
    print(f"Output:           {args.output_file}")


if __name__ == "__main__":
    main()