import base64
import gzip
import sys
import json
import re
from cloudpathlib import AnyPath, CloudPath

def process_bedgraph_content(content, bin_size=100):
    lines = [line.strip() for line in content.splitlines() if line.strip() and not line.startswith('#')]
    regions = []
    for line_num, line in enumerate(lines, 1):
        parts = line.split('\t')
        if len(parts) >= 4:
            try:
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                value_str = parts[3]
                if ':' in value_str:
                    value_str = value_str.split(':')[-1]
                value = float(value_str)
                if not (value != value or value in [float('inf'), float('-inf')]):
                    regions.append((chrom, start, end, value))
            except (ValueError, IndexError):
                print(f"Warning: skipping malformed line {line_num}")
                continue

    if not regions:
        return ""

    regions.sort(key=lambda x: (x[0], x[1]))
    dense_lines = []
    current_pos = 0
    current_chrom = ""
    for chrom, start, end, value in regions:
        if chrom != current_chrom:
            current_chrom = chrom
            current_pos = 0
        if start > current_pos and (start - current_pos) < 1_000_000:
            dense_lines.append(f"{chrom}\t{current_pos}\t{start}\t0")
        dense_lines.append(f"{chrom}\t{start}\t{end}\t{value}")
        current_pos = end

    return '\n'.join(dense_lines)


def process_junction_content(content):
    minimal_lines = []
    for line_num, line in enumerate(content.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith('#'):
            continue

        parts = line.split()
        if len(parts) < 3:
            print(f"Warning: skipping malformed line {line_num}")
            continue

        chrom = parts[0]
        try:
            start = int(parts[1])
            end = int(parts[2])
        except ValueError:
            print(f"Warning: invalid start/end at line {line_num}")
            continue

        col4 = '.'
        if len(parts) >= 4 and parts[3].strip():
            metadata = parts[3].split(';')
            filtered = [m for m in metadata if m.startswith('motif=') or m.startswith('uniquely_mapped=')]
            if filtered:
                col4 = ';'.join(filtered)

        try:
            score = int(parts[4]) if len(parts) >= 5 else 1
        except ValueError:
            score = 1

        strand = parts[5] if len(parts) >= 6 and parts[5] in ('+', '-') else '+'
        minimal_lines.append(f"{chrom}\t{start}\t{end}\t{col4}\t{score}\t{strand}")

    return '\n'.join(minimal_lines)


def compress_content(content):
    if not content:
        content = "chr1\t0\t1000\t0"
    compressed = gzip.compress(content.encode('utf-8'))
    return base64.b64encode(compressed).decode('utf-8')


def extract_variant_uberon(filepath):
    parts = str(filepath).split('/')
    variant = uberon = None
    for part in parts:
        if re.match(r'^chr.+?:', part):
            variant = part
        elif part.startswith("UBERON:"):
            uberon = part
    return variant, uberon


def generate_html(compressed_tracks, genome="hg38", page_title="IGV.js Viewer", header_title="IGV.js Viewer", variant=None, template_path="src/igv_template.html"):
    template_path = AnyPath(template_path)
    html_template = template_path.read_text()

    locus = None
    if variant:
        parts = variant.split(':')
        if len(parts) >= 2:
            chrom = parts[0]
            try:
                pos = int(parts[1])
                start = max(1, pos - 500_000)
                end = pos + 500_000
                locus = f"{chrom}:{start}-{end}"
            except ValueError:
                pass

    igv_config = f"""{{
            genome: '{genome}',
            tracks: tracks,
            minimumBases: 1,
            showRuler: true,
            showCenterGuide: true,
            pixelDensity: 5"""
    if locus:
        igv_config += f",\n            locus: '{locus}'"
    igv_config += "\n        }"

    html_content = (
        html_template
        .replace('{page_title}', page_title)
        .replace('{header_title}', header_title)
        .replace('{compressed_tracks_json}', json.dumps(compressed_tracks))
        .replace('{igv_config}', igv_config)
    )
    return html_content


def extract_file_data(file_string):
    regex = r'igv_(?P<chr>.*?)_(?P<pos>.*?)_(?P<ref>.*?)_(?P<alt>.*?)_UBERON_(?P<uberon>.*?)_(?P<tissue>.*?)\.html$'
    match = re.search(regex, file_string)
    if match:
        return {
            'chromosome': match.group('chr'),
            'position': match.group('pos'),
            'ref': match.group('ref'),
            'alt': match.group('alt'),
            'uberon': match.group('uberon'),
            'tissue': match.group('tissue'),
            'filename': file_string
        }
    return None


def create_open_button(file_string):
    return f"""
        <button onclick="window.open('{file_string}', '_blank')" 
                style="background-color: #4CAF50; color: white; padding: 8px 16px; border: none; 
                       border-radius: 4px; cursor: pointer; font-family: 'Trebuchet MS', Trebuchet, Arial, sans-serif;"
                onmouseover="this.style.backgroundColor='#45a049'"
                onmouseout="this.style.backgroundColor='#4CAF50'">
            Open
        </button>
    """


def create_index_html(output_html_files, index_template_path="src/index_template.html"):
    template = AnyPath(index_template_path).read_text()
    table_rows = ""
    for file_string in output_html_files:
        file_data = extract_file_data(file_string)
        if file_data:
            table_rows += f"""
                <tr>
                    <td>{file_data['chromosome']}</td>
                    <td>{file_data['position']}</td>
                    <td>{file_data['ref']}</td>
                    <td>{file_data['alt']}</td>
                    <td>{file_data['uberon']}</td>
                    <td>{file_data['tissue']}</td>
                    <td>{create_open_button(file_string)}</td>
                </tr>
            """
    return template.replace('<!-- ROWS_WILL_BE_INSERTED_HERE -->', table_rows)


def main():
    if len(sys.argv) != 3:
        print("Usage: python3 embed_tracks.py <file_list.txt> <output_root>")
        sys.exit(1)

    file_list_path = AnyPath(sys.argv[1])
    output_root = AnyPath(sys.argv[2])

    # Ensure output directory exists (works for local & cloud)
    if isinstance(output_root, CloudPath):
        # CloudPath.mkdir() is a no-op if already exists
        output_root.mkdir(exist_ok=True)
    else:
        output_root.mkdir(parents=True, exist_ok=True)

    # Read file list
    file_paths = [line.strip() for line in file_list_path.read_text().splitlines() if line.strip()]

    grouped_files = {}
    for fp in file_paths:
        filepath = AnyPath(fp)
        variant, uberon = extract_variant_uberon(filepath)
        if not variant or not uberon:
            print(f"Skipping file (cannot extract variant/UBERON): {filepath}")
            continue
        grouped_files.setdefault((variant, uberon), []).append(filepath)

    output_html_files = []

    for (variant, uberon), files in grouped_files.items():
        compressed_tracks = {}
        for filepath in files:
            fname = filepath.stem
            print(f"Processing: {filepath}")

            content = filepath.read_text()

            if "junction" in fname.lower():
                processed = process_junction_content(content)
            else:
                processed = process_bedgraph_content(content)

            compressed_tracks[fname] = compress_content(processed)

        page_title = f"{variant} - {uberon}"
        header_title = f"Variant: {variant} | Tissue: {uberon}"
        html_content = generate_html(
            compressed_tracks,
            page_title=page_title,
            header_title=header_title,
            variant=variant
        )

        safe_variant = variant.replace(':', '_').replace('>', '_')
        safe_uberon = uberon.replace(':', '_')
        output_file = output_root / f"igv_{safe_variant}_{safe_uberon}.html"
        output_file.write_text(html_content)
        output_html_files.append(output_file.name)
        print(f"HTML generated: {output_file} with {len(compressed_tracks)} tracks.")

    # Generate index.html
    index_content = create_index_html(output_html_files)
    index_file = output_root / "index.html"
    index_file.write_text(index_content)
    print(f"Master index generated: {index_file} with {len(output_html_files)} links.")


if __name__ == "__main__":
    main()