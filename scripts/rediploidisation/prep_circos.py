#!/usr/bin/env python3

from __future__ import annotations

"""
Prepare Circos input directories for one species and one plot layer.

Input is the metadata-rich links TSV from make_links.py. This script writes:

    complete/
        karyotype.txt
        <plot>.links.tsv
        circos.conf

    branch_specific/branch_<redip_branch>/
        karyotype.txt
        <plot>.branch_<redip_branch>.links.tsv
        circos.conf

The complete plot shows all links for the species/layer. Branch-specific plots
show only links assigned to one redip branch/colour, which helps with visual
clutter. This replaces the older behaviour where per-branch link files were
written but only one top-level circos.conf was generated.

Branch colours and ambiguous branch calls
--------------------------------------------
Branch colours are assigned here using a Magma-style sequential palette.
Branch IDs are ordered from youngest to oldest using branch_sort_key. The
youngest/LORe end uses the warm orange-yellow end of the spectrum, while the
oldest/AORe end uses the dark purple/blue end.

For ambiguous rediploidisation calls, Circos plotting uses
oldest_possible_redip_branch: the earliest/oldest branch compatible with the
observed gene tree. redip_branch remains in the input metadata as the youngest
compatible branch, but it is not used to choose the plotted branch when
oldest_possible_redip_branch is available.

Older links files fall back to the compatible branch list, then the range,
then redip_branch. Colours use all focal-species branch definitions.

The assigned colour is added here when writing the 7-column Circos links files
for both the complete and branch-specific plots. The metadata-rich input links
TSV from make_links.py does not need a colour column.
"""

import argparse
import csv
import gzip
import json
import shutil
from fractions import Fraction
import re
from collections import defaultdict
from pathlib import Path


# Magma-inspired palette sampled from warm/yellow to dark purple.
# Branches are ordered youngest -> oldest, so the AORe/oldest end is purple.
MAGMA_PALETTE = [
    "color=252,253,191",
    "color=254,221,132",
    "color=254,180,123",
    "color=246,137,120",
    "color=225,100,112",
    "color=192,70,120",
    "color=150,46,126",
    "color=106,31,129",
    "color=63,15,112",
    "color=28,16,68",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prepare complete and branch-specific Circos inputs."
    )
    parser.add_argument("--species", required=True, help="Plot label, usually species.plot_level.")
    parser.add_argument("--circos-links", required=True)
    parser.add_argument("--chr-bed", required=True)
    parser.add_argument("--branch-definitions", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--self-synteny", type=Path, help="GENESPACE self synHits TSV (gzip supported)")
    parser.add_argument("--focal-species", help="Genome ID for validating self-synteny rows")
    parser.add_argument("--min-classified-pairs", type=int, default=3)
    parser.add_argument("--chr-label-size", type=int, default=80)
    parser.add_argument("--tick-label-size", type=int, default=34)
    parser.add_argument(
        "--allow-empty",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "If no links remain after filtering, write a README and branch_summary.tsv "
            "but do not create circos.conf files. Enabled by default so empty plot "
            "levels do not fail the whole workflow."
        ),
    )
    return parser.parse_args()


def safe_label(value: str) -> str:
    """Make a value safe for filenames while preserving readable branch IDs."""
    value = str(value).strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    return value or "unknown"


def branch_sort_key(value: str) -> tuple[int, str]:
    try:
        return (0, f"{int(value):010d}")
    except ValueError:
        return (1, value)


def get_plot_branch(row: dict[str, str]) -> str:
    """Return earliest/oldest compatible branch for plotting, with fallback."""
    oldest = (row.get("oldest_possible_redip_branch") or "").strip()
    if oldest:
        return oldest
    compatible = (row.get("compatible_redip_branches") or "").strip()
    if compatible:
        return max((x.strip() for x in compatible.split(",") if x.strip()), key=branch_sort_key)
    branch_range = (row.get("redip_branch_range") or "").strip()
    if branch_range:
        return max(branch_range.split("-"), key=branch_sort_key)
    return (row.get("redip_branch") or "").strip()


def assign_magma_branch_colors(branch_definitions: Path) -> dict[str, str]:
    """Use all defined branches, including branches without observed links."""
    with branch_definitions.open(newline="") as handle:
        branch_ids = sorted({row[0].strip() for row in csv.reader(handle, delimiter="\t")
                             if row and row[0].strip().isdigit()}, key=branch_sort_key)
    if not branch_ids:
        raise ValueError("No numeric branch IDs in branch definitions")
    # Interpolate the upstream Magma samples for more than ten branches.
    anchors = [tuple(map(int, c.split("=")[1].split(","))) for c in MAGMA_PALETTE]
    colors = {}
    for i, branch in enumerate(branch_ids):
        x = i * (len(anchors) - 1) / max(1, len(branch_ids) - 1)
        lo = int(x)
        hi = min(lo + 1, len(anchors) - 1)
        rgb = [round(a + (b-a)*(x-lo)) for a,b in zip(anchors[lo], anchors[hi])]
        colors[branch] = "color=" + ",".join(map(str, rgb))
    return colors


def apply_branch_colors(
    rows: list[dict[str, str]],
    branch_colors: dict[str, str],
) -> list[dict[str, str]]:
    """Return rows with the Circos color field replaced by branch palette colours."""
    recolored: list[dict[str, str]] = []

    for row_number, row in enumerate(rows, start=1):
        branch = get_plot_branch(row)
        if not branch:
            raise ValueError(
                f"Row {row_number} has no usable redip branch; cannot assign Magma colour."
            )
        if branch not in branch_colors:
            raise ValueError(f"No Magma colour assigned for redip_branch '{branch}'.")

        updated = row.copy()
        updated["color"] = branch_colors[branch]
        recolored.append(updated)

    return recolored


def chromosome_sort_key(chrom: str):
    """
    Sort chromosomes naturally, grouping subgenomes.

    Examples:
      chr1, chr2, chr10
      chrA1, chrA2, chrA10, chrB1, chrB2, chrB10
    """
    match = re.fullmatch(r"chr([A-Za-z]*)(\d+)", chrom, re.IGNORECASE)

    if match:
        subgenome = match.group(1).upper()
        number = int(match.group(2))
        return (0, subgenome, number, chrom)

    parts = re.split(r"(\d+)", chrom)
    natural = tuple(
        (0, int(part)) if part.isdigit()
        else (1, part.lower())
        for part in parts
    )
    return (1, natural)


def make_karyotype(chr_bed: Path, out_karyotype: Path) -> list[str]:
    """
    Create a Circos karyotype from the chromosome-length BED.
    Preserve original chromosome IDs and sort naturally.
    """
    chromosomes = {}
    out_karyotype.parent.mkdir(parents=True, exist_ok=True)

    with open(chr_bed, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")

        for row in reader:
            if not row or row[0].startswith("#") or len(row) < 3:
                continue

            chrom = row[0].strip()

            try:
                start = int(row[1])
                end = int(row[2])
            except ValueError:
                raise ValueError(f"Invalid chromosome coordinates: {row}")

            if start < 0 or end <= start:
                raise ValueError(f"Invalid chromosome interval: {row}")

            if chrom in chromosomes:
                raise ValueError(f"Duplicate chromosome in BED: {chrom}")

            chromosomes[chrom] = (start, end)

    if not chromosomes:
        raise ValueError(f"No valid chromosomes found in {chr_bed}")

    chr_names = sorted(chromosomes, key=chromosome_sort_key)

    with open(out_karyotype, "w") as out:
        for chrom in chr_names:
            start, end = chromosomes[chrom]
            out.write(
                f"chr\t-\t{chrom}\t{chrom}\t{start}\t{end}\tblack\n"
            )

    return chr_names



def load_links(circos_tsv: Path) -> list[dict[str, str]]:
    with open(circos_tsv, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if reader.fieldnames is None:
            raise ValueError(f"Circos links file appears to have no header: {circos_tsv}")

        required = {
            "chr1", "start1", "end1",
            "chr2", "start2", "end2",
            "redip_branch",
        }

        missing = sorted(required - set(reader.fieldnames))
        if missing:
            raise ValueError(
                f"Circos links file {circos_tsv} is missing required columns: "
                + ", ".join(missing)
            )

        return list(reader)


def filter_main_chr_rows(rows: list[dict[str, str]], valid_chr: set[str]) -> list[dict[str, str]]:
    valid_chr_lookup = {chrom.lower(): chrom for chrom in valid_chr}
    kept: list[dict[str, str]] = []
    for row in rows:
        chr1 = (row.get("chr1") or "").strip()
        chr2 = (row.get("chr2") or "").strip()
        chr1_key = chr1.lower()
        chr2_key = chr2.lower()
        if chr1_key in valid_chr_lookup and chr2_key in valid_chr_lookup:
            updated_row = row.copy()
            updated_row["chr1"] = valid_chr_lookup[chr1_key]
            updated_row["chr2"] = valid_chr_lookup[chr2_key]
            kept.append(updated_row)
    return kept


def write_links_file(rows: list[dict[str, str]], out_path: Path) -> None:
    """Write the 7-column Circos link file consumed by circos.conf, including colour."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        for row in rows:
            writer.writerow([
                row["chr1"].strip(),
                row["start1"].strip(),
                row["end1"].strip(),
                row["chr2"].strip(),
                row["start2"].strip(),
                row["end2"].strip(),
                row["color"].strip(),
            ])


def compatible_branches(row, valid_branches):
    """Explicit sets take precedence; legacy ranges are inclusive."""
    explicit = (row.get("compatible_redip_branches") or "").strip()
    if explicit:
        branches = set(x.strip() for x in explicit.split(",") if x.strip())
    else:
        branch_range = (row.get("redip_branch_range") or "").strip()
        youngest = (row.get("youngest_possible_redip_branch") or row.get("redip_branch") or "").strip()
        oldest = (row.get("oldest_possible_redip_branch") or youngest).strip()
        if branch_range:
            bounds = branch_range.split("-")
            youngest, oldest = bounds[0], bounds[-1]
        if not youngest:
            return frozenset()
        if youngest not in valid_branches or oldest not in valid_branches or int(youngest) > int(oldest):
            raise ValueError(f"Invalid branch range: {youngest}-{oldest}")
        branches = {b for b in valid_branches if int(youngest) <= int(b) <= int(oldest)}
    if not branches or not branches <= set(valid_branches):
        raise ValueError(f"Invalid compatible branches: {branches}")
    return frozenset(branches)


def pair_key(a, b):
    return tuple(sorted((a, b)))


def index_pair_calls(rows, valid_branches):
    """Deduplicate unordered gene pairs; conflicting calls are excluded, not guessed."""
    calls = defaultdict(set)
    for row in rows:
        a, b = row.get("link_gene1"), row.get("link_gene2")
        if not a or not b:
            raise ValueError("Synteny track requires link_gene1/link_gene2; regenerate links with updated make_links.py")
        if a == b:
            continue
        branches = compatible_branches(row, valid_branches)
        if branches:
            calls[pair_key(a, b)].add(branches)
    return calls


def summarize_block(pairs, calls, min_pairs=3):
    weights = defaultdict(Fraction)
    n = conflicts = 0
    for pair in set(pairs):
        sets = calls.get(pair, set())
        if len(sets) > 1:
            conflicts += 1
        elif len(sets) == 1:
            branches = next(iter(sets))
            n += 1
            for branch in branches:
                weights[branch] += Fraction(1, len(branches))
    dominant = max(weights, key=lambda b: (weights[b], branch_sort_key(b))) if weights else ""
    fraction = weights[dominant] / n if n else Fraction(0)
    status = ("no_data" if not n else "insufficient_pairs" if n < min_pairs else
              "majority" if fraction > Fraction(1, 2) else "no_majority")
    return weights, n, conflicts, dominant, fraction, status


def read_self_blocks(path, species, chromosome_bounds):
    """Use only non-identical, explicit GENESPACE anchor pairs with block IDs."""
    blocks = {}
    opener = gzip.open if path.suffix == ".gz" else open
    lookup = {c.lower(): c for c in chromosome_bounds}
    with opener(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"blkID", "isAnchor", "genome1", "genome2", "id1", "id2",
                    "chr1", "chr2", "start1", "end1", "start2", "end2"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Missing GENESPACE columns: {required - set(reader.fieldnames or [])}")
        for row in reader:
            if row["genome1"] != species or row["genome2"] != species:
                raise ValueError(f"Non-focal self-synteny row in {path}")
            if row["isAnchor"].lower() not in {"true", "t", "1"} or row["blkID"] in {"", "NA"}:
                continue
            if not row["id1"] or not row["id2"] or row["id1"] == row["id2"]:
                continue
            if any(row[f"chr{i}"].lower() not in lookup for i in (1, 2)):
                continue
            ends = []
            for i in (1, 2):
                chrom = lookup[row[f"chr{i}"].lower()]
                start, end = int(row[f"start{i}"]), int(row[f"end{i}"])
                lo, hi = chromosome_bounds[chrom]
                if not lo <= start < end <= hi:
                    raise ValueError(f"Anchor outside chromosome bounds: {chrom}:{start}-{end}")
                ends.append((chrom, start, end, row[f"id{i}"]))
            ends.sort(key=lambda e: (chromosome_sort_key(e[0]), e[1], e[2], e[3]))
            key = (row["blkID"], ends[0][0], ends[1][0])
            block = blocks.setdefault(key, {"pairs": set(), "intervals": [[e[0], e[1], e[2]] for e in ends]})
            block["pairs"].add(pair_key(ends[0][3], ends[1][3]))
            for interval, e in zip(block["intervals"], ends):
                interval[1] = min(interval[1], e[1])
                interval[2] = max(interval[2], e[2])
    return blocks


def write_block_track(blocks, calls, output_dir, min_pairs):
    track = output_dir / "syntenic_blocks.track.txt"
    summary = output_dir / "syntenic_block_redip_summary.tsv"
    with track.open("w") as t, summary.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["block_id", "chr1", "start1", "end1", "chr2", "start2", "end2",
                         "n_anchor_pairs", "n_classified_pairs", "n_conflicting_pairs", "dominant_branch",
                         "dominant_branch_fraction", "block_colour_branch", "block_colour_status", "branch_weights"])
        for key, block in sorted(blocks.items()):
            weights, n, conflicts, dominant, fraction, status = summarize_block(block["pairs"], calls, min_pairs)
            branch = dominant if status == "majority" else ""
            name = f"redip_block_{branch}" if branch else "redip_block_grey"
            for chrom, start, end in block["intervals"]:
                t.write(f"{chrom}\t{start}\t{end}\tfill_color={name}\n")
            writer.writerow([key[0], *block["intervals"][0], *block["intervals"][1], len(block["pairs"]), n,
                             conflicts, dominant, float(fraction) if n else "", branch, status,
                             json.dumps({b: str(weights[b]) for b in sorted(weights, key=branch_sort_key)})])
    return track


def write_circos_conf(
    plot_name: str,
    out_conf: Path,
    karyotype_path: Path,
    links_path: Path,
    track_path: Path | None = None,
    branch_colors: dict | None = None,
    chr_label_size: int = 80,
    tick_label_size: int = 34,
) -> None:
    """Write a self-contained Circos configuration for one links file."""
    track_conf = ""
    if track_path is not None and track_path.stat().st_size:
        colors = "\n".join(f"redip_block_{b} = {c.split('=', 1)[1]}" for b, c in branch_colors.items())
        track_conf = f"""<colors>
redip_block_grey = 180,180,180
{colors}
</colors>
<plots>
<plot>
type = highlight
file = {track_path.name}
r0 = 0.80r
r1 = 0.82r
stroke_thickness = 0
</plot>
</plots>
"""
    conf = f"""karyotype = {karyotype_path.name}

chromosomes_units = 1000000

<ideogram>
<spacing>
default = 0.01r
</spacing>

radius           = 0.85r
thickness        = 30p
fill             = yes
stroke_color     = black
stroke_thickness = 2p

show_label       = yes
label_font       = default
label_radius     = dims(ideogram,radius_outer) + 0.08r
label_size       = {chr_label_size}p
label_parallel   = yes
</ideogram>

<ticks>
show_ticks       = yes
show_tick_labels = yes
multiplier = 1e-6

<tick>
spacing        = 10u
size           = 10p
thickness      = 2p
color          = black
show_label     = no
</tick>

<tick>
spacing        = 20u
size           = 16p
thickness      = 2p
color          = black
show_label     = yes
label_size     = {tick_label_size}p
label_offset   = 10p
format         = %d
</tick>
</ticks>

{track_conf}
<links>
<link>
file          = {links_path.name}
radius        = 0.78r
bezier_radius = 0.1r
thickness     = 2p
color         = eval(var(color))
z             = 10
record_limit  = 100000
</link>
</links>

<image>
dir               = .
file              = circos_{plot_name}
png               = yes
svg               = yes
radius            = 1800p
background        = white
angle_offset      = -90
auto_alpha_colors = yes
auto_alpha_steps  = 5
</image>

<<include etc/colors_fonts_patterns.conf>>
<<include etc/housekeeping.conf>>
"""
    out_conf.write_text(conf)


def prepare_one_circos_dir(
    plot_name: str,
    out_dir: Path,
    chr_bed: Path,
    rows: list[dict[str, str]],
    track: Path | None = None,
    branch_colors: dict | None = None,
    chr_label_size: int = 80,
    tick_label_size: int = 34,
) -> None:
    """Write one runnable Circos directory."""
    out_dir.mkdir(parents=True, exist_ok=True)
    karyotype_path = out_dir / "karyotype.txt"
    links_path = out_dir / f"{plot_name}.links.tsv"
    conf_path = out_dir / "circos.conf"

    make_karyotype(chr_bed, karyotype_path)
    write_links_file(rows, links_path)
    local_track = None
    if track is not None:
        local_track = out_dir / track.name
        shutil.copyfile(track, local_track)
    write_circos_conf(
        plot_name=plot_name,
        out_conf=conf_path,
        karyotype_path=karyotype_path,
        links_path=links_path,
        track_path=local_track, branch_colors=branch_colors,
        chr_label_size=chr_label_size, tick_label_size=tick_label_size,
    )

    with open(out_dir / "README.txt", "w") as out:
        out.write(f"Plot name: {plot_name}\n")
        out.write(f"Rows: {len(rows)}\n")
        out.write(f"Links: {links_path.name}\n")
        out.write(f"Circos config: {conf_path.name}\n")


def write_empty_outputs(output_dir: Path, species: str, reason: str) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    with open(output_dir / "README.txt", "w") as out:
        out.write(f"Species/plot: {species}\n")
        out.write("No Circos config was written.\n")
        out.write(f"Reason: {reason}\n")
    with open(output_dir / "branch_summary.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["plotted_branch_id", "link_rows", "color"])
        writer.writerow(["complete", 0, ""])
    (output_dir / "NO_LINKS.txt").write_text(reason + "\n")


def main() -> None:
    args = parse_args()
    if min(args.min_classified_pairs, args.chr_label_size, args.tick_label_size) < 1:
        raise ValueError("Minimum pairs and label sizes must be positive")

    species = args.species
    circos_tsv = Path(args.circos_links)
    chr_bed = Path(args.chr_bed)
    output_dir = Path(args.output_dir)

    if not chr_bed.exists():
        raise FileNotFoundError(f"Missing chromosome BED for {species}: {chr_bed}")
    if not circos_tsv.exists():
        raise FileNotFoundError(f"Missing Circos links TSV for {species}: {circos_tsv}")

    output_dir.mkdir(parents=True, exist_ok=True)

    # Build a temporary karyotype once to identify valid main chromosomes.
    tmp_karyotype = output_dir / "_tmp_karyotype_check.txt"
    chr_names = make_karyotype(chr_bed, tmp_karyotype)
    chromosome_bounds = {r[2]: (int(r[4]), int(r[5])) for r in (line.split() for line in tmp_karyotype.read_text().splitlines())}
    tmp_karyotype.unlink(missing_ok=True)
    valid_chr = set(chr_names)

    all_rows = load_links(circos_tsv)
    kept_rows = filter_main_chr_rows(all_rows, valid_chr)

    branch_colors = (assign_magma_branch_colors(Path(args.branch_definitions))
                     if kept_rows or args.self_synteny is not None else {})
    track = None
    if args.self_synteny is not None:
        if not args.focal_species:
            raise ValueError("--focal-species is required with --self-synteny")
        blocks = read_self_blocks(args.self_synteny, args.focal_species, chromosome_bounds)
        calls = index_pair_calls(kept_rows, branch_colors)
        track = write_block_track(blocks, calls, output_dir, args.min_classified_pairs)
    if not kept_rows:
        reason = f"No links remained after filtering to main chromosomes for {species}."
        if args.allow_empty:
            write_empty_outputs(output_dir, species, reason)
            print(reason)
            return
        raise ValueError(reason)

    # Assign a consistent Magma colour to each defined branch. Branch IDs are
    # sorted youngest -> oldest, so the oldest/AORe end is dark purple.
    kept_rows = apply_branch_colors(kept_rows, branch_colors)

    # Complete plot: all links for this species/layer.
    complete_dir = output_dir / "complete"
    prepare_one_circos_dir(
        plot_name=safe_label(species),
        out_dir=complete_dir,
        chr_bed=chr_bed,
        rows=kept_rows,
        track=track, branch_colors=branch_colors,
        chr_label_size=args.chr_label_size, tick_label_size=args.tick_label_size,
    )

    # Branch-specific plots: one plot per earliest/oldest compatible branch.
    branch_rows: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row_number, row in enumerate(kept_rows, start=1):
        branch = get_plot_branch(row)
        if not branch:
            raise ValueError(
                f"Row {row_number} in {circos_tsv} has no usable redip branch. "
                "Cannot create branch-specific Circos plots."
            )
        branch_rows[branch].append(row)

    branch_specific_root = output_dir / "branch_specific"
    for branch in sorted(branch_rows, key=branch_sort_key):
        branch_label = f"branch_{safe_label(branch)}"
        plot_name = f"{safe_label(species)}.{branch_label}"
        prepare_one_circos_dir(
            plot_name=plot_name,
            out_dir=branch_specific_root / branch_label,
            chr_bed=chr_bed,
            rows=branch_rows[branch],
            track=track, branch_colors=branch_colors,
            chr_label_size=args.chr_label_size, tick_label_size=args.tick_label_size,
        )

    with open(output_dir / "branch_summary.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["plotted_branch_id", "link_rows", "color"])
        writer.writerow(["complete", len(kept_rows), "mixed"])
        for branch in sorted(branch_rows, key=branch_sort_key):
            writer.writerow([
                branch,
                len(branch_rows[branch]),
                branch_colors[branch],
            ])

    with open(output_dir / "README.txt", "w") as out:
        out.write(f"Species/plot: {species}\n")
        out.write(f"Rows retained on main chromosomes: {len(kept_rows)}\n")
        out.write("Complete plot directory: complete\n")
        out.write("Branch-specific plot directories (earliest/oldest compatible branch):\n")
        for branch in sorted(branch_rows, key=branch_sort_key):
            branch_label = f"branch_{safe_label(branch)}"
            out.write(
                f"  branch_specific/{branch_label}\t"
                f"{len(branch_rows[branch])} rows\t"
                f"{branch_colors[branch]}\n"
            )
        out.write(
            "Palette: Magma-style; youngest/LORe end = warm yellow-orange, "
            "oldest/AORe end = dark purple.\n"
        )

    print(f"Prepared Circos inputs for {species}")
    print(f"Output directory: {output_dir}")


if __name__ == "__main__":
    main()
