import base64
import gzip
import sys
import os
from pathlib import Path
import json
import re
def process_bedgraph_content(content, bin_size=100):
    """Process bedgraph content from string instead of file"""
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
        if start > current_pos and (start - current_pos) < 1000000:
            dense_lines.append(f"{chrom}\t{current_pos}\t{start}\t0")
        dense_lines.append(f"{chrom}\t{start}\t{end}\t{value}")
        current_pos = end

    return '\n'.join(dense_lines)

def process_junction_content(content):
    """Process junction content from string instead of file"""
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
def convert_bedgraph_to_dense_content(filepath, bin_size=100):
    """Convert sparse BEDGRAPH to denser format by binning/interpolating"""
    with open(filepath, 'r') as f:
        lines = [line.strip() for line in f if line.strip() and not line.startswith('#')]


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
                print(f"Warning: skipping malformed line {line_num} in {filepath}")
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
        if start > current_pos and (start - current_pos) < 1000000:
            dense_lines.append(f"{chrom}\t{current_pos}\t{start}\t0")
        dense_lines.append(f"{chrom}\t{start}\t{end}\t{value}")
        current_pos = end

    return '\n'.join(dense_lines)

def convert_junction_bed_to_minimal_content(filepath):
    """
    Convert a junction BED file to minimal BED format for IGV sashimi tracks.
    Ensures 6 columns: chrom, start, end, name, score, strand
    Preserves motif= and uniquely_mapped= info if available.
    Works even if the original file uses spaces instead of tabs.
    """
    minimal_lines = []

    with open(filepath, 'r') as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            # Split on any whitespace (spaces or tabs)
            parts = line.split()
            if len(parts) < 3:
                print(f"Warning: skipping malformed line {line_num} in {filepath}: {line}")
                continue

            chrom = parts[0]
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                print(f"Warning: invalid start/end at line {line_num} in {filepath}: {line}")
                continue

            # Column 4: preserve motif= or uniquely_mapped= if present
            col4 = '.'
            if len(parts) >= 4 and parts[3].strip():
                metadata = parts[3].split(';')
                filtered = [m for m in metadata if m.startswith('motif=') or m.startswith('uniquely_mapped=')]
                if filtered:
                    col4 = ';'.join(filtered)

            # Column 5: score (supporting reads)
            try:
                score = int(parts[4]) if len(parts) >= 5 else 1
            except ValueError:
                score = 1

            # Column 6: strand
            strand = parts[5] if len(parts) >= 6 and parts[5] in ('+', '-') else '+'

            minimal_lines.append(f"{chrom}\t{start}\t{end}\t{col4}\t{score}\t{strand}")

    return '\n'.join(minimal_lines)

def compress_content(content):
    """Compress content and return base64 encoded string"""
    if not content:
        content = "chr1\t0\t1000\t0"
    compressed = gzip.compress(content.encode('utf-8'))
    return base64.b64encode(compressed).decode('utf-8')

def extract_variant_uberon(filename):
    """Extract variant (chr:pos:ref>alt) and UBERON code from filename"""
    parts = filename.split('/')
    variant = None
    uberon = None
    for part in parts:
        if re.match(r'^chr\d+:', part):
            variant = part
        elif part.startswith("UBERON:"):
            uberon = part
    return variant, uberon

def generate_html(compressed_tracks, genome="hg38", page_title="IGV.js Viewer", header_title="IGV.js Viewer", variant=None, template_path="src/igv_template.html"):
    """Generate IGV.js HTML with embedded tracks and custom title/header"""

    # Load the IGV template
    with open(template_path, 'r') as f:
        html_template = f.read()

    # Calculate locus from variant if provided
    locus = None
    if variant:
        # Parse variant format: chr1:12345:A>T
        parts = variant.split(':')
        if len(parts) >= 2:
            chrom = parts[0]
            try:
                pos = int(parts[1])
                # Create 1MB window centered on variant (500kb each side)
                start = max(1, pos - 500000)
                end = pos + 500000
                locus = f"{chrom}:{start}-{end}"
            except ValueError:
                pass

    # Add locus to IGV browser configuration if available
    igv_config = f"""{{
            genome: '{genome}',
            tracks: tracks,
            minimumBases: 1,
            showRuler: true,
            showCenterGuide: true,
            pixelDensity: 5"""

    if locus:
        igv_config += f""",
            locus: '{locus}'"""

    igv_config += "\n        }"

    # Replace placeholders in the template using string replacement
    html_content = html_template.replace('{page_title}', page_title)
    html_content = html_content.replace('{header_title}', header_title)
    html_content = html_content.replace('{compressed_tracks_json}', json.dumps(compressed_tracks))
    html_content = html_content.replace('{igv_config}', igv_config)

    return html_content

def extract_file_data(file_string):
    """Extract data from file string using regex"""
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
    """Create the Open button"""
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
    """Create the index.html file using a template"""
    # Load the template
    with open(index_template_path, 'r') as f:
        template = f.read()

    # Generate table rows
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

    # Replace placeholder with actual rows
    index_content = template.replace('<!-- ROWS_WILL_BE_INSERTED_HERE -->', table_rows)

    return index_content
def main():
    if len(sys.argv) != 3:
        print("Usage: python3 embed_tracks.py <file_list.txt> <output_root>")
        sys.exit(1)

    file_list_path = sys.argv[1]
    output_root = Path(sys.argv[2])
    is_gcs_output = str(output_root).startswith('gs://')

    # Initialize GCS client if needed
    if is_gcs_output or any(filepath.startswith('gs://') for filepath in [file_list_path]):
        from google.cloud import storage
        client = storage.Client()

    # Only create output directory if it's not a GCS path
    if not is_gcs_output:
        output_root.mkdir(parents=True, exist_ok=True)

    # Read file list (handle both local and GCS)
    if file_list_path.startswith('gs://'):
        bucket_name = file_list_path.split('/')[2]
        blob_path = '/'.join(file_list_path.split('/')[3:])
        bucket = client.bucket(bucket_name)
        blob = bucket.blob(blob_path)
        file_list_content = blob.download_as_text()
        file_paths = [line.strip() for line in file_list_content.splitlines() if line.strip()]
    else:
        with open(file_list_path, 'r') as f:
            file_paths = [line.strip() for line in f if line.strip()]

    grouped_files = {}
    for filepath in file_paths:
        filename = Path(filepath).as_posix()
        variant, uberon = extract_variant_uberon(filename)
        if not variant or not uberon:
            print(f"Skipping file (cannot extract variant/UBERON): {filepath}")
            continue
        key = (variant, uberon)
        grouped_files.setdefault(key, []).append(filepath)

    output_html_files = []

    for (variant, uberon), files in grouped_files.items():
        compressed_tracks = {}
        for filepath in files:
            fname = Path(filepath).stem
            print(f"Processing: {filepath}")

            # Handle GCS file reading
            if filepath.startswith('gs://'):
                bucket_name = filepath.split('/')[2]
                blob_path = '/'.join(filepath.split('/')[3:])
                bucket = client.bucket(bucket_name)
                blob = bucket.blob(blob_path)
                file_content = blob.download_as_text()

                # Process content directly from string
                if "junction" in fname.lower():
                    content = process_junction_content(file_content)
                else:
                    content = process_bedgraph_content(file_content)
            else:
                if "junction" in fname.lower():
                    content = convert_junction_bed_to_minimal_content(filepath)
                else:
                    content = convert_bedgraph_to_dense_content(filepath)

            compressed_tracks[fname] = compress_content(content)

        page_title = f"{variant} - {uberon}"
        header_title = f"Variant: {variant} | Tissue: {uberon}"

        html_content = generate_html(compressed_tracks, page_title=page_title, header_title=header_title, variant=variant)

        safe_variant = variant.replace(':', '_').replace('>', '_')
        safe_uberon = uberon.replace(':', '_')

        if is_gcs_output:
            # Write to GCS
            bucket_name = str(output_root).split('/')[2]
            blob_path = '/'.join(str(output_root).split('/')[3:]) + f"/igv_{safe_variant}_{safe_uberon}.html"
            bucket = client.bucket(bucket_name)
            blob = bucket.blob(blob_path)
            blob.upload_from_string(html_content, content_type='text/html')
            output_file = f"gs://{bucket_name}/{blob_path}"
            output_html_files.append(f"igv_{safe_variant}_{safe_uberon}.html")
        else:
            # Write to local filesystem
            output_file = output_root / f"igv_{safe_variant}_{safe_uberon}.html"
            with open(output_file, 'w') as f:
                f.write(html_content)
            output_html_files.append(output_file.name)

        print(f"HTML generated: {output_file} with {len(compressed_tracks)} tracks.")

    # Generate master index.html
    index_content = create_index_html(output_html_files)

    if is_gcs_output:
        # Write index to GCS
        bucket_name = str(output_root).split('/')[2]
        blob_path = '/'.join(str(output_root).split('/')[3:]) + "/index.html"
        bucket = client.bucket(bucket_name)
        blob = bucket.blob(blob_path)
        blob.upload_from_string(index_content, content_type='text/html')
        index_file = f"gs://{bucket_name}/{blob_path}"
    else:
        # Write index to local filesystem
        index_file = output_root / "index.html"
        with open(index_file, "w") as f:
            f.write(index_content)

    print(f"Master index generated: {index_file} with {len(output_html_files)} links.")
if __name__ == "__main__":
    main()