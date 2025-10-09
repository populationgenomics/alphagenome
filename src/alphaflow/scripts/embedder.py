"""
Track embedding utility.

Converts generated BedGraph and junction BED files into:
  1. Dense/minimal textual representations (filling small gaps with zeroes for BedGraph
     and normalizing junction BED lines).
  2. Base64 compressed payloads embedded inside lightweight igv.js HTML pages.
  3. An index HTML linking all per variant pages.

Supported input paths include local filesystem and common cloud prefixes (gs://, s3://, etc.).
File grouping logic:
  - Files are grouped by (variant, UBERON) where `variant` matches patterns like
    chr1:12345:A>T or chr2:2000:AT>G (including simple indels).
  - Each group becomes a single HTML page containing all associated tracks.

Outputs:
  - igv_<variant>_<UBERON>.html pages.
  - index.html master listing.

Assumptions:
  - Track file names (or parent directories) contain both a variant string and an UBERON:ID.
  - BedGraph lines use four standard fields; junction BED may have variable whitespace.

Potential extensions (not implemented):
  - Parallel compression for large track sets.
  - Optional gzip of produced HTML pages.
  - Configurable flank size for initial IGV locus.
"""

import base64
import gzip
import json
import re
import sys
from math import isnan
from pathlib import Path

import cloudpathlib

# ---------------------------------------------------------------------------
# Path helpers
# ---------------------------------------------------------------------------


def is_cloud_path(path_str):
    """Check if a path string is a cloud path."""
    cloud_prefixes = ['gs://', 's3://', 'az://', 'http://', 'https://']
    return any(path_str.startswith(prefix) for prefix in cloud_prefixes)


def get_path_obj(path_str):
    """Get the appropriate path object (CloudPath or Path) based on the path string."""
    if is_cloud_path(path_str):
        return cloudpathlib.CloudPath(path_str)
    return Path(path_str)


def process_bedgraph_content(content):
    """
    Normalize BedGraph text (already in memory).

    Steps:
      - Strip comments / blank lines.
      - Parse chrom,start,end,value.
      - Skip NaN / inf.
      - Sort and fill small intra chrom gaps (< GAP_LENGTH_LIMIT) with zero lines.
    Returns empty string if no valid regions.
    """
    lines = [line.strip() for line in content.splitlines() if line.strip() and not line.startswith('#')]
    number_of_bed_fields = 4  # BEDGRAPH has 4 fields: chrom, start, end, value
    regions = []
    for line_num, line in enumerate(lines, 1):
        parts = line.split('\t')
        if len(parts) >= number_of_bed_fields:
            try:
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                value_str = parts[3]
                if ':' in value_str:
                    value_str = value_str.split(':')[-1]
                value = float(value_str)
                if not (isnan(value) or value in [float('inf'), float('-inf')]):
                    regions.append((chrom, start, end, value))
            except (ValueError, IndexError):
                print(f'Warning: skipping malformed line {line_num}')
                continue

    if not regions:
        return ''

    regions.sort(key=lambda x: (x[0], x[1]))

    # ---------------------------------------------------------------------------
    # Constants
    # ---------------------------------------------------------------------------
    dense_lines = []
    current_pos = 0
    current_chrom = ''
    gap_length_limit = 1048576  # 1MB

    # ---------------------------------------------------------------------------
    # Content normalization helpers
    # ---------------------------------------------------------------------------

    for chrom, start, end, value in regions:
        if chrom != current_chrom:
            current_chrom = chrom
            current_pos = 0
        if start > current_pos and (start - current_pos) < gap_length_limit:
            dense_lines.append(f'{chrom}\t{current_pos}\t{start}\t0')
        dense_lines.append(f'{chrom}\t{start}\t{end}\t{value}')
        current_pos = end

    return '\n'.join(dense_lines)


def process_junction_content(content):
    """
    Normalize junction BED content (already in memory) to 6 mandatory columns:
      chrom  start  end  name  score  strand
    Retains motif= and uniquely_mapped= metadata if present.
    """
    minimal_lines = []
    min_junction_content_fields = 3

    for line_num, raw_line in enumerate(content.splitlines(), 1):
        line = raw_line.strip()
        if not line or line.startswith('#'):
            continue

        parts = line.split()
        if len(parts) < min_junction_content_fields:
            print(f'Warning: skipping malformed line {line_num}')
            continue

        chrom = parts[0]
        try:
            start = int(parts[1])
            end = int(parts[2])
        except ValueError:
            print(f'Warning: invalid start/end at line {line_num}')
            continue

        col4 = '.'
        if len(parts) >= 4 and parts[3].strip():  # there is metadata
            metadata = parts[3].split(';')
            filtered = [m for m in metadata if m.startswith(('motif=', 'uniquely_mapped='))]
            if filtered:
                col4 = ';'.join(filtered)

        try:
            score = int(parts[4]) if len(parts) >= 5 else 1
            # default to 1 if there arent at least 5 fields
        except ValueError:
            score = 1

        strand = parts[5] if len(parts) >= 6 and parts[5] in ('+', '-') else '+'
        # default to '+' if there arent 6 fields or if strand is not +/-

        minimal_lines.append(f'{chrom}\t{start}\t{end}\t{col4}\t{score}\t{strand}')

    return '\n'.join(minimal_lines)


def convert_bedgraph_to_dense_content(filepath):
    """File based variant of process_bedgraph_content for existing BedGraph files."""
    path_obj = get_path_obj(filepath)
    with path_obj.open('r') as f:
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
                if not (isnan(value) or value in [float('inf'), float('-inf')]):
                    regions.append((chrom, start, end, value))
            except (ValueError, IndexError):
                print(f'Warning: skipping malformed line {line_num} in {filepath}')
                continue

    if not regions:
        return ''

    regions.sort(key=lambda x: (x[0], x[1]))
    dense_lines = []
    current_pos = 0
    current_chrom = ''
    for chrom, start, end, value in regions:
        if chrom != current_chrom:
            current_chrom = chrom
            current_pos = 0
        if start > current_pos and (start - current_pos) < 1000000:
            dense_lines.append(f'{chrom}\t{current_pos}\t{start}\t0')
        dense_lines.append(f'{chrom}\t{start}\t{end}\t{value}')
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

    path_obj = get_path_obj(filepath)
    with path_obj.open('r') as f:
        for line_num, raw_line in enumerate(f, 1):
            line = raw_line.strip()
            if not line or line.startswith('#'):
                continue

            # Split on any whitespace (spaces or tabs)
            parts = line.split()
            if len(parts) < 3:
                print(f'Warning: skipping malformed line {line_num} in {filepath}: {line}')
                continue

            chrom = parts[0]
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                print(f'Warning: invalid start/end at line {line_num} in {filepath}: {line}')
                continue

            # Column 4: preserve motif= or uniquely_mapped= if present
            col4 = '.'
            if len(parts) >= 4 and parts[3].strip():
                metadata = parts[3].split(';')
                filtered = [m for m in metadata if m.startswith(('motif=', 'uniquely_mapped='))]
                if filtered:
                    col4 = ';'.join(filtered)

            # Column 5: score (supporting reads)
            try:
                score = int(parts[4]) if len(parts) >= 5 else 1
            except ValueError:
                score = 1

            # Column 6: strand
            strand = parts[5] if len(parts) >= 6 and parts[5] in ('+', '-') else '+'

            minimal_lines.append(f'{chrom}\t{start}\t{end}\t{col4}\t{score}\t{strand}')

    return '\n'.join(minimal_lines)


# ---------------------------------------------------------------------------
# Compression / parsing helpers
# ---------------------------------------------------------------------------


def compress_content(content):
    """Compress content and return base64 encoded string"""
    if not content:
        content = 'chr1\t0\t1000\t0'
    compressed = gzip.compress(content.encode('utf-8'))
    return base64.b64encode(compressed).decode('utf-8')


def extract_variant_uberon(path_str):
    """
    Extract variant and UBERON (optionally with tissue) from a full local/cloud path.
    Supports:
      chr9:16418873:GCACA>G
      chr1:12345:A>T
      chr2:2000:AT>G
      chr3:3000:A>AT (simple insertion)
    Returns (variant, uberon) or (None, None) if not found.
    """
    variant = None
    uberon = None

    # Split path to avoid matching across separators
    segments = re.split(r'[\\/]', path_str)

    # Variant: chr + chrom (numbers or X/Y/M), position, REF>ALT with REF/ALT = 1+ ACGTN or '-'
    var_re = re.compile(r'^chr[0-9XYM]+:\d+:[ACGTN\-]+>[ACGTN\-]+$', re.IGNORECASE)
    for seg in segments:
        if var_re.match(seg):
            variant = seg
            break

    # UBERON pattern (optional tissue after another colon)
    uberon_re = re.compile(r'^UBERON:\d+(?::[A-Za-z0-9_\-]+)?$')
    for seg in segments:
        if uberon_re.match(seg):
            uberon = seg
            break

    return variant, uberon


def generate_html(
    compressed_tracks,
    genome='hg38',
    page_title='IGV.js Viewer',
    header_title='IGV.js Viewer',
    variant=None,
    template_path='src/igv_template.html',
):
    """Generate IGV.js HTML with embedded tracks and custom title/header"""

    template_path_obj = get_path_obj(template_path)
    with template_path_obj.open('r') as f:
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
                locus = f'{chrom}:{start}-{end}'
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

    igv_config += '\n        }'

    # Replace placeholders in the template using string replacement
    html_content = html_template.replace('{page_title}', page_title)
    html_content = html_content.replace('{header_title}', header_title)
    html_content = html_content.replace('{compressed_tracks_json}', json.dumps(compressed_tracks))
    return html_content.replace('{igv_config}', igv_config)


def extract_file_data(file_string):
    """
    Parse structured parts out of an IGV HTML filename.

    Expected pattern:
      igv_<chr>_<pos>_<ref>_<alt>_UBERON_<uberon>_<tissue>.html
    """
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
            'filename': file_string,
        }
    return None


def create_open_button(file_string, output_root):
    """
    Return HTML snippet for a button opening the provided file in a new tab
    using the Google Cloud Storage browser URL.
    NOTE: This requires the user to be signed into an authorized Google account.
    """
    # Convert output_root to string if it's a Path object
    output_root_str = str(output_root)

    # Example output_root: gs://cpg-kidgen-test-web/alphagenome/100_genes_test/html_output
    # Extract the bucket and path part after 'gs://'
    if output_root_str.startswith('gs://'):
        # Use regex to capture the bucket name and the path
        match = re.match(r'gs://([^/]+)/(.+)', output_root_str)
        if match:
            bucket_name = match.group(1)  # e.g., cpg-kidgen-test-web
            path_after_bucket = match.group(2)  # e.g., alphagenome/100_genes_test/html_output
            # Construct the GCS browser URL - fixed the extra space
            gcs_browser_url = f'https://storage.cloud.google.com/{bucket_name}/{path_after_bucket}/{file_string}'
        else:
            # Handle case where the gs:// format is unexpected
            raise ValueError(f'Invalid output_root format: {output_root_str}')
    else:
        # Handle case where output_root doesn't start with gs://
        raise ValueError(f'output_root does not appear to be a GCS path (starts with gs://): {output_root_str}')

    return f"""
        <button onclick="window.open('{gcs_browser_url}', '_blank')"
                style="background-color: #4CAF50; color: white; padding: 8px 16px; border: none;
                       border-radius: 4px; cursor: pointer; font-family: 'Trebuchet MS', Trebuchet, Arial, sans-serif;"
                onmouseover="this.style.backgroundColor='#45a049'"
                onmouseout="this.style.backgroundColor='#4CAF50'">
            Open
        </button>
    """


def create_index_html(output_html_files, output_root, index_template_path='src/index_template.html'):
    """
    Build consolidated index HTML referencing all per variant IGV pages.

    Only files matching expected naming convention are tabulated.
    """
    template_path_obj = get_path_obj(index_template_path)
    with template_path_obj.open('r') as f:
        template = f.read()

    # Generate table rows
    table_rows = ''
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
                    <td>{create_open_button(file_string, output_root)}</td>
                </tr>
            """

    # Replace placeholder with actual rows
    return template.replace('<!-- ROWS_WILL_BE_INSERTED_HERE -->', table_rows)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main():
    """
    CLI entrypoint.

    Usage:
        python embedder.py file_list.txt output_dir

    file_list.txt:
        One absolute or relative path per line pointing to track files.

    Groups files by (variant, UBERON) extracted from their paths and generates:
      - One IGV HTML per group.
      - Master index.html with links.
    """
    if len(sys.argv) != 3:
        print('Usage: python3 embed_tracks.py <file_list.txt> <output_root>')
        sys.exit(1)

    file_list_path = sys.argv[1]
    output_root = get_path_obj(sys.argv[2])

    file_list_path_obj = get_path_obj(file_list_path)
    with file_list_path_obj.open('r') as f:
        file_paths = [line.strip() for line in f if line.strip()]

    grouped_files = {}
    for filepath in file_paths:
        # Use full path (not just the basename)
        variant, uberon = extract_variant_uberon(filepath)
        if not variant or not uberon:
            print(f'Skipping file (cannot extract variant/UBERON): {filepath}')
            continue
        key = (variant, uberon)
        grouped_files.setdefault(key, []).append(filepath)

    output_html_files = []
    for (variant, uberon), files in grouped_files.items():
        compressed_tracks = {}
        for filepath in files:
            fname = get_path_obj(filepath).stem
            print(f'Processing: {filepath}')
            path_obj = get_path_obj(filepath)
            with path_obj.open('r') as f:
                file_content = f.read()
            if 'junction' in fname.lower():
                content = process_junction_content(file_content)
            else:
                content = process_bedgraph_content(file_content)
            compressed_tracks[fname] = compress_content(content)

        page_title = f'{variant} - {uberon}'
        header_title = f'Variant: {variant} | Tissue: {uberon}'

        safe_variant = variant.replace(':', '_').replace('>', '_')
        safe_uberon = uberon.replace(':', '_')
        output_file_path = output_root / f'igv_{safe_variant}_{safe_uberon}.html'
        with output_file_path.open('w') as f:
            f.write(generate_html(compressed_tracks, page_title=page_title, header_title=header_title, variant=variant))
        output_html_files.append(output_file_path.name)
        print(f'HTML generated: {output_file_path} with {len(compressed_tracks)} tracks.')

    index_content = create_index_html(output_html_files, output_root)
    index_file_path = output_root / 'index.html'
    with index_file_path.open('w') as f:
        f.write(index_content)
    print(f'Master index generated: {index_file_path} with {len(output_html_files)} links.')


if __name__ == '__main__':
    main()
