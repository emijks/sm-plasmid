#!/usr/bin/env python3
"""Render the QC report for reads aligned to their own de novo assembly."""

import argparse
import csv
import re
from dataclasses import dataclass
from html import escape
from pathlib import Path
from urllib.parse import quote
from zipfile import ZipFile


PLOT_CONTIGS = 5
MAX_BINS = 500


@dataclass(frozen=True)
class Contig:
    name: str
    length: int
    covered_bases: int
    mean_depth: float
    mean_mapq: float


def read_contigs(path):
    with path.open(encoding='utf-8', newline='') as source:
        contigs = [
            Contig(row['#rname'], int(row['endpos']) - int(row['startpos']) + 1,
                   int(row['covbases']), float(row['meandepth']), float(row['meanmapq']))
            for row in csv.DictReader(source, delimiter='\t')
        ]
    if not contigs:
        raise ValueError(f'No contigs in coverage table: {path}')
    return sorted(contigs, key=lambda contig: (-contig.length, contig.name))


def primary_read_counts(flagstat):
    counts = {}
    for line in flagstat.splitlines():
        match = re.match(r'^(\d+) \+ (\d+) (.+)$', line)
        if match:
            label = match[3].split(' (', 1)[0]
            counts[label] = int(match[1]) + int(match[2])

    if 'primary' in counts and 'primary mapped' in counts:
        return counts['primary'], counts['primary mapped']
    # Older flagstat formats include mapped non-primary BWA records in both totals.
    non_primary = counts['secondary'] + counts['supplementary']
    return counts['in total'] - non_primary, counts['mapped'] - non_primary


def read_depth_ranges(path, contigs):
    by_name = {contig.name: contig for contig in contigs}
    ranges = {contig.name: [None] * min(MAX_BINS, contig.length) for contig in contigs}
    with path.open(encoding='utf-8') as source:
        for line in source:
            name, position, depth = line.split()
            if name in ranges:
                bins = ranges[name]
                index = (int(position) - 1) * len(bins) // by_name[name].length
                value = int(depth)
                previous = bins[index]
                bins[index] = (value, value) if previous is None else (
                    min(previous[0], value), max(previous[1], value))
    return ranges


def depth_plot(contig, ranges):
    label = escape(contig.name)
    if any(bounds is None for bounds in ranges):
        return f'<figure><figcaption>{label}</figcaption><p>Depth data unavailable.</p></figure>'

    peak = max(high for _, high in ranges)
    scale = max(1, peak)
    x_start, x_end = 72, 754
    y_top, y_bottom = 18, 122
    points = [
        (x_start + index * (x_end - x_start) / max(1, len(ranges) - 1),
         y_bottom - low * (y_bottom - y_top) / scale,
         y_bottom - high * (y_bottom - y_top) / scale)
        for index, (low, high) in enumerate(ranges)
    ]
    lower = [f'{x:.2f},{y:.2f}' for x, y, _ in points]
    upper = [f'{x:.2f},{y:.2f}' for x, _, y in points]
    band = ' '.join(lower + upper[::-1])
    return f'''<figure>
      <figcaption>{label}</figcaption>
      <svg viewBox="0 0 780 165" role="img" aria-label="Read depth for {label}">
        <path class="axis" d="M{x_start} {y_top} V{y_bottom} H{x_end}"/>
        <text x="64" y="24" text-anchor="end">{scale:,}×</text>
        <text x="64" y="126" text-anchor="end">0×</text>
        <polygon class="range" points="{band}"/>
        <polyline class="depth" points="{' '.join(lower)}"/>
        <polyline class="depth" points="{' '.join(upper)}"/>
        <circle class="range" cx="{points[0][0]:.2f}" cy="{points[0][2]:.2f}" r="2"/>
        <text x="{x_start}" y="144">1</text>
        <text x="{x_end}" y="144" text-anchor="end">{contig.length:,} bp</text>
      </svg>
    </figure>'''


def fastqc_status(path):
    with ZipFile(path) as archive:
        member = next(name for name in archive.namelist() if name.endswith('/summary.txt'))
        rows = archive.read(member).decode('utf-8').splitlines()
    return {module: status for status, module, _ in (line.split('\t', 2) for line in rows)}


def render_table(headers, rows, status_columns=()):
    heading = ''.join(f'<th scope="col">{escape(header)}</th>' for header in headers)
    body = []
    for row in rows:
        first, *values = row
        cells = [f'<th scope="row">{escape(first)}</th>']
        for index, value in enumerate(values, start=1):
            css_class = value.lower() if index in status_columns and value in ('PASS', 'WARN', 'FAIL') else ''
            cells.append(f'<td class="{css_class}">{escape(value)}</td>')
        body.append('<tr>' + ''.join(cells) + '</tr>')
    return f'<div class="table-wrap"><table><thead><tr>{heading}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'


def render_report(args):
    contigs = read_contigs(args.coverage)
    flagstat = args.flagstat.read_text(encoding='utf-8')
    total_reads, mapped_reads = primary_read_counts(flagstat)
    mapped_fraction = f'{mapped_reads / total_reads:.1%}' if total_reads else 'Unavailable'
    total_length = sum(contig.length for contig in contigs)
    largest = contigs[0]
    largest_share = largest.length / total_length
    plots = contigs[:PLOT_CONTIGS]
    ranges = read_depth_ranges(args.depth, plots)
    depth_plots = '\n'.join(depth_plot(contig, ranges[contig.name]) for contig in plots)
    contig_table = render_table(
        ('Contig', 'Length (bp)', 'Bases covered ≥1×', 'Mean depth', 'Mean MAPQ'),
        ((contig.name, f'{contig.length:,}', f'{contig.covered_bases / contig.length:.2%}',
          f'{contig.mean_depth:,.1f}×', f'{contig.mean_mapq:.1f}') for contig in contigs),
    )
    qc_r1, qc_r2 = (fastqc_status(path) for path in args.fastqc)
    fastqc_table = render_table(
        ('Module', 'R1', 'R2'),
        ((module, qc_r1.get(module, 'Unavailable'), qc_r2.get(module, 'Unavailable'))
         for module in dict.fromkeys([*qc_r1, *qc_r2])),
        status_columns=(1, 2),
    )
    sample = escape(args.sample)
    r1_link = quote(f'{args.sample}.R1.fastqc.html')
    r2_link = quote(f'{args.sample}.R2.fastqc.html')
    return f'''<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>De novo assembly report · {sample}</title>
  <style>
    * {{ box-sizing: border-box; }}
    body {{ margin: 0; background: #f5f7fa; color: #15263a; font: 16px/1.5 system-ui, sans-serif; }}
    main {{ max-width: 1050px; margin: auto; padding: 2rem clamp(1rem, 5vw, 3rem) 4rem; }}
    h1, h2, p {{ margin-top: 0; }}
    h1 {{ font-size: clamp(1.7rem, 5vw, 2.5rem); margin-bottom: .3rem; }}
    h2 {{ margin-bottom: .65rem; }}
    section {{ margin-top: 1.8rem; }}
    .metrics {{ display: flex; flex-wrap: wrap; gap: .75rem; margin: 1.4rem 0 1rem; }}
    .metrics > div {{ flex: 1 1 12rem; background: white; border: 1px solid #d5dee9; padding: .8rem 1rem; border-radius: .6rem; }}
    dd {{ margin: .25rem 0 0; font-size: 1.4rem; font-weight: 650; }}
    .table-wrap {{ overflow-x: auto; }}
    table {{ width: 100%; border-collapse: collapse; background: white; }}
    th, td {{ border-bottom: 1px solid #d5dee9; padding: .5rem .7rem; text-align: left; }}
    thead {{ background: #e8eef5; }}
    tbody th {{ overflow-wrap: anywhere; min-width: 10rem; font-weight: 500; }}
    td {{ white-space: nowrap; font-variant-numeric: tabular-nums; }}
    .note {{ color: #42566f; }}
    figure {{ margin: .75rem 0; padding: .7rem; background: white; border: 1px solid #d5dee9; border-radius: .6rem; }}
    figcaption {{ font-weight: 600; overflow-wrap: anywhere; }}
    svg {{ display: block; width: 100%; }}
    svg text {{ fill: #42566f; font-size: 15px; }}
    .axis {{ fill: none; stroke: #8293a8; }}
    .range {{ fill: #a7d4ee; }}
    .depth {{ fill: none; stroke: #1b6593; stroke-width: 1.4; stroke-linejoin: round; }}
    .pass {{ color: #126943; }} .warn {{ color: #8a4c02; }} .fail {{ color: #a32626; }}
    a {{ color: #124e7a; }}
    summary {{ cursor: pointer; font-weight: 600; }}
    pre {{ overflow: auto; background: white; padding: 1rem; }}
  </style>
</head>
<body>
<main>
  <h1>De novo assembly report</h1>
  <p>{sample}</p>
  <dl class="metrics">
    <div><dt>Contigs</dt><dd>{len(contigs):,}</dd></div>
    <div><dt>Assembled bases</dt><dd>{total_length:,} bp</dd></div>
    <div><dt>Trimmed reads mapped to assembly</dt><dd>{mapped_fraction}</dd></div>
  </dl>
  <p class="note">{mapped_reads:,} of {total_reads:,} primary read records mapped across all contigs.
    The longest contig is {largest.length:,} bp and accounts for {largest_share:.1%} of assembled bases.</p>
  <section>
    <h2>Contigs by length</h2>
    {contig_table}
    <p class="note">Coverage measures read support for each assembled sequence.
      Circularity requires separate evidence that reads span the junction.</p>
  </section>
  <section>
    <h2>Depth along the longest contigs</h2>
    <p class="note">Showing {len(plots)} of {len(contigs)} contigs, each in up to {MAX_BINS:,} windows.
      The two lines mark minimum and maximum depth per window. Each chart has its own depth scale.</p>
    {depth_plots}
  </section>
  <section>
    <h2>FastQC before trimming</h2>
    <p>Full reports <a href="{r1_link}">R1</a> · <a href="{r2_link}">R2</a></p>
    {fastqc_table}
  </section>
  <section>
    <details><summary>Full alignment statistics</summary><pre>{escape(flagstat)}</pre></details>
  </section>
</main>
</body>
</html>
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--coverage', type=Path, required=True)
    parser.add_argument('--flagstat', type=Path, required=True)
    parser.add_argument('--depth', type=Path, required=True)
    parser.add_argument('--fastqc', type=Path, nargs=2, metavar=('R1_ZIP', 'R2_ZIP'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(render_report(args), encoding='utf-8')


if __name__ == '__main__':
    main()
