"""
AlphaGenome BedGraph Plotter

Generates IGV / browser compatible genomic tracks (BedGraph + BED) from
AlphaGenome model predictions for:
  - RNA-seq signal (reference / alternate / delta)
  - Splice site probability tracks
  - Splice site usage tracks
  - Splice junction arcs (BED)

Workflow (high level):
1. Read a TSV of variants (required columns: CHROM, POS, REF, ALT).
2. Pre-filter variants by splice site usage scores (single scorer) vs threshold.
3. For each ontology: batch variants, request model predictions, and write tracks.
4. Produce a manifest of generated files and (optionally) a TSV of significant scores.

Design notes:
- Track generation is split into small classes for cohesion.
- Multiprocessing pools operate per batch to limit memory retention.
- Output directory hierarchy: <output_root>/<variants_file_stem>/<variant>/<ONTOLOGY:biosample>/<track_type>/*.bedgraph
- Cloud paths are supported via cloudpathlib; local dirs are created conditionally.

Potential improvements (not implemented):
- Retry / backoff on API errors.
- Streaming write of significant results.
- Configurable thresholds per ontology.
"""

# ruff: noqa: PD011, PLR0915, ARG002

import io
import json
import multiprocessing as mp
from argparse import ArgumentParser
from csv import DictReader
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.models import dna_client, variant_scorers
from cloudpathlib.anypath import to_anypath
from google.cloud import secretmanager
from pyfaidx import Fasta
# ---------------------------------------------------------------------------
# Configuration / globals
# ---------------------------------------------------------------------------



# Load from JSON file translation of uberon codes to readable biosample names

with open('src/ontology_to_biosample_mapping.json') as file:
    ontology_to_biosample = json.load(file)


THRESHOLD = 0.001
client = secretmanager.SecretManagerServiceClient()

# Build the resource name of the secret version
name = "projects/1051897107465/secrets/alphagenome_api_key/versions/latest"
request = {"name": name}
# Access the secret version
response = client.access_secret_version(request=request)

# Return the secret payload as a string
api_key=response.payload.data.decode("UTF-8")

# ---------------------------------------------------------------------------
# Utility functions
# ---------------------------------------------------------------------------

def load_variants_table(path: str) -> list[genome.Variant]:
    """Load variants from a TSV file.

    Reads a tab-separated file containing variant information and converts
    each row into a genome.Variant object.

    Args:
        path: Path to the TSV file. Must contain columns: CHROM, POS, REF, ALT

    Returns:
        List of genome.Variant objects parsed from the input file

    Raises:
        FileNotFoundError: If the input file doesn't exist
        KeyError: If required columns are missing from the TSV
        ValueError: If POS column contains non-integer values

    """
    variants = []
    with to_anypath(path).open() as tsv_reader:
        reader = DictReader(tsv_reader, delimiter='\t')
        for row in reader:
            variants.append(
                genome.Variant(
                    chromosome=row['CHROM'],
                    position=int(row['POS']),
                    reference_bases=row['REF'],
                    alternate_bases=row['ALT'],
                )
            )
    return variants

class BedGraphWriter:
    """
    Responsible for constructing destination paths and writing BedGraph files.

    Directory structure:
        <output_root>/<variants_file_stem>/<variant>/<ontology:biosample>/<track_group>/*.bedgraph

    Track naming conventions:
        - RNA-seq: rna_seq_<track_type>_<track_name>.bedgraph
        - Splice sites / usage: <track_type>_<track_name>.bedgraph
        - Junctions: <track_type>_<track_name>.bed

    Args:
        var_file: Original variants TSV path (used to derive root subdir).
        output_root: Root output directory or cloud prefix.
        ontology: Current ontology term (used within directory path).
    """

    def __init__(
        self,
        var_file: str,
        output_root: str,
        ontology: str,
    ):
        self.output_root = output_root.rstrip('/')
        self.default_view_limits = '-1:1'
        self.positive_color = '0,0,255'  # blue
        self.negative_color = '220,20,60'  # red

        # Derive base directory name from var_file stem
        var_stem = var_file.split('/')[-1].split('.')[0]
        self.bedgraph_dir = f"{self.output_root}/{var_stem}"

        # Color mapping for track types
        self.track_colors = {
            'reference': ('128,128,128', '128,128,128'),  # grey
            'alternate': ('169,0,17', '169,0,17'),  # red
            'delta': ('255,192,0', '255,192,0'),  # yellow
        }

    def get_output_path(self, variant, track_name: str, track_type: str, ontology: str, output_type: str) -> str:
        """
        Compute hierarchical output path for a track.

        Args:
            variant: Variant object (stringified for directory naming).
            track_name: Human-readable source track name.
            track_type: reference|alternate|delta.
            ontology: Ontology CURIE.
            output_type: rna_seq|splice_sites|splice_site_usage|junctions.

        Returns:
            Full path (local or cloud).
        """
        def replace_spaces(text) -> str:
            """Replace spaces with underscores in text."""
            if text is None:
                return "unknown"
            return str(text).replace(' ', '_')

        dir_mappings = {
            'rna_seq': 'RNAseq',
            'splice_sites': 'splice_sites',
            'splice_site_usage': 'splice_site_usage',
            'junctions': 'junctions',
        }

        # Group by sample (variant)
        variant_dir = f"{self.bedgraph_dir}/{replace_spaces(variant)}"
        ontology_dir_name = (f'{replace_spaces(ontology)}:'
                             f'{replace_spaces(ontology_to_biosample.get(ontology, "unknown"))}')
        ontology_dir = f"{variant_dir}/{ontology_dir_name}"
        specific_dir = f"{ontology_dir}/{replace_spaces(dir_mappings.get(output_type, output_type))}"

        if output_type == 'junctions':
            filename = f'{replace_spaces(track_type)}_{replace_spaces(track_name)}.bed'
        else:
            filename = (
                f'{output_type}_{replace_spaces(track_type)}_{replace_spaces(track_name)}.bedgraph'
                if output_type == 'rna_seq'
                else f'{replace_spaces(track_type)}_{replace_spaces(track_name)}.bedgraph'
            )
        output_path = f"{specific_dir}/{filename}"

        # Create parent directories only for local paths
        output_path_obj = to_anypath(output_path)
        # Check if it's a local path using cloudpathlib's method
        if hasattr(output_path_obj, 'is_local'):
            if output_path_obj.is_local():
                output_path_obj.parent.mkdir(parents=True, exist_ok=True)
            # Fallback: check for common cloud path patterns
        elif not any(output_path.startswith(prefix) for prefix in ['gs://', 's3://', 'az://', 'http://', 'https://']):
            Path(output_path).parent.mkdir(parents=True, exist_ok=True)

        return output_path
    def write_bedgraph(
        self,
        variant: Any,
        interval: Any,
        values: np.ndarray,
        track_name: str,
        output_type: str,
        ontology: str,
        track_type: str = 'reference',
    ) -> str:
        """Write a complete BedGraph file with header and data.

        Creates a properly formatted BedGraph file with browser directives,
        track definition line, and compressed genomic data.

        Args:
            variant: Variant being analyzed
            interval: Genomic interval for the data
            values: Array of numeric values for each position
            track_name: Display name for the track
            output_type: Type of output (rna_seq, splice_sites, etc.)
            ontology: Ontology term for organization
            track_type: Track category (reference, alternate, delta)

        Returns:
            Path to the created BedGraph file

        Raises:
            IOError: If file cannot be written
        """
        output_path = self.get_output_path(variant, track_name, track_type, ontology, output_type)

        # Create parent directories if it's a local path
        output_path_obj = to_anypath(output_path)
        if hasattr(output_path_obj, 'is_local') and output_path_obj.is_local():
            output_path_obj.parent.mkdir(parents=True, exist_ok=True)
        elif not output_path.startswith(('http://', 'https://', 'gs://', 's3://')):
            # For local paths without explicit is_local method
            Path(output_path).parent.mkdir(parents=True, exist_ok=True)

        compressed_data = self._compress_values(values, interval.chromosome, interval.start)

        with output_path_obj.open('w') as f:
            # Write header
            for line in self._create_header(interval):
                f.write(f'{line}\n')

            # Write track definition
            f.write(self._create_track_line(track_name, track_type))

            # Write data
            for chrom, start, end, value in compressed_data:
                f.write(f'{chrom}\t{start}\t{end}\t{value:.6f}\n')

        return output_path

    def _create_header(self, interval) -> list[str]:
        """Return simple header lines (browser directives minimized for igv.js)."""
        return [
            '#gffTags',  # igv.js prefers this over browser directives
        ]

    def _create_track_line(self, track_name: str, track_type: str = 'reference') -> str:
        """
        Construct the BedGraph track definition line.

        IGV attributes chosen:
            - graphType=points: better for sparse spike signals.
            - autoScale=false + viewLimits: stable axis.
        """
        # Get colors based on track type
        color = self.track_colors.get(track_type, (self.positive_color, self.negative_color))

        return (
            f'#track type=bedGraph '
            f'name="{track_name}" '
            f'description="{track_name} ({track_type})" '
            f'color="{color}" '
            f'viewLimits={self.default_view_limits} '
            f'autoScale=false '
            f'graphType=points\n'
        )

    def _compress_values(self, values, chrom: str, start: int) -> list[tuple[str, int, int, float]]:
        """
        Merge adjacent positions with similar numeric values (within 2% dynamic range)
        to reduce file size.

        Returns:
            List of (chrom, start, end, value) segments.
        """
        if len(values) == 0:
            return []
        # Determine minimal difference threshold relative to dynamic range
        data_range = np.nanmax(values) - np.nanmin(values)
        min_delta = data_range * 0.02

        current_region_start = start
        current_region_value = values[0]
        rows_for_file = []
        final_pos = start

        for position, value in enumerate(values[1:], start=start + 1):
            if np.isnan(value):
                continue

            if abs(value - current_region_value) > min_delta:
                rows_for_file.append((chrom, current_region_start, position, current_region_value))
                current_region_start = position
                current_region_value = value

            final_pos = position

        # Add final region
        rows_for_file.append((chrom, current_region_start, final_pos + 1, current_region_value))
        return rows_for_file


class BaseTrackGenerator:
    """
    Common utilities shared by different track generator subclasses.

    Responsibilities:
        - Indel realignment of alternate track arrays.
        - Extraction / transformation helpers.
    """

    def __init__(self, bedgraph_writer: BedGraphWriter):
        self.writer = bedgraph_writer

    def _realign_indel_values(self, variant, interval, values: list[float]) -> list[float]:
        """Realign values for indel variants to maintain coordinate mapping.

        For insertions: removes values at insertion site and pads with NaN
        For deletions: inserts NaN values to maintain coordinate alignment

        Args:
            variant: Variant with potential indel
            interval: Genomic interval
            values: Original values array

        Returns:
            Realigned values array maintaining original length
        """
        ref_len = len(variant.reference_bases)
        alt_len = len(variant.alternate_bases)

        if ref_len == alt_len:
            return values

        alter_by = abs(alt_len - ref_len)
        original_length = len(values)
        midpoint = variant.position - interval.start

        if alt_len > ref_len:
            # Insertion
            if midpoint + alter_by <= len(values):
                mean_val = np.nanmean(values[midpoint : midpoint + alter_by])
                values = values[:midpoint] + values[midpoint + alter_by :] + [np.nan] * alter_by
                if midpoint < len(values):
                    values[midpoint] = mean_val
        else:
            # Deletion
            values = np.insert(values, midpoint, [np.nan] * alter_by).tolist()

        return values[:original_length]

    def _get_values_array(self, values_data, index: int) -> np.ndarray:
        """Extract values array from data structure."""
        return np.array([val[index] for val in values_data])

    def _process_track_values(self, variant, interval, values_raw: list[float]) -> np.ndarray:
        """Process track values with indel realignment if needed."""
        if len(variant.reference_bases) != len(variant.alternate_bases):
            values_processed = self._realign_indel_values(variant, interval, values_raw)
        else:
            values_processed = values_raw
        return np.array(values_processed)


class RNAseqTrackGenerator(BaseTrackGenerator):
    """Generates RNA-seq tracks for variant analysis.

    Creates reference, alternate, and delta (difference) tracks for all
    available RNA-seq datasets from the AlphaGenome predictions.
    """

    def __init__(self, bedgraph_writer: BedGraphWriter):
        super().__init__(bedgraph_writer)

    def generate_all_tracks(self, variant, interval, scores, ontology: str) -> list[str]:
        """Generate all RNA-seq tracks for a variant.

        Creates reference, alternate, and delta tracks for each RNA-seq
        dataset present in the scores.

        Args:

            variant: Variant being analyzed
            interval: Genomic interval
            scores: AlphaGenome prediction scores
            ontology: Ontology term for file organization

        Returns:
            List of paths to generated BedGraph files
        """
        if not hasattr(scores.reference, 'rna_seq'):
            return []

        generated_files: list[str] = []

        for index in range(scores.reference.rna_seq.num_tracks):
            track_name = scores.reference.rna_seq.names[index]
            track_strand = scores.reference.rna_seq.strands[index]
            full_track_name = f'{track_name} {track_strand}'

            # Generate all three track types
            ref_file = self._generate_reference_track(variant, interval, scores, index, full_track_name, ontology)
            alt_file = self._generate_alternate_track(variant, interval, scores, index, full_track_name, ontology)
            delta_file = self._generate_delta_track(variant, interval, scores, index, full_track_name, ontology)

            generated_files.extend([ref_file, alt_file, delta_file])

        return generated_files

    def _generate_reference_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate reference sequence track."""
        ref_series = self._get_values_array(scores.reference.rna_seq.values, index)
        return self.writer.write_bedgraph(variant, interval, ref_series, track_name, 'rna_seq', ontology, 'reference')

    def _generate_alternate_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate alternate sequence track with indel realignment."""
        alt_raw = [val[index] for val in scores.alternate.rna_seq.values]
        alt_series = self._process_track_values(variant, interval, alt_raw)
        return self.writer.write_bedgraph(variant, interval, alt_series, track_name, 'rna_seq', ontology, 'alternate')

    def _generate_delta_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate delta (difference) track."""
        ref_series = self._get_values_array(scores.reference.rna_seq.values, index)
        alt_raw = [val[index] for val in scores.alternate.rna_seq.values]
        alt_series = self._process_track_values(variant, interval, alt_raw)
        delta_series = np.subtract(alt_series, ref_series)
        return self.writer.write_bedgraph(variant, interval, delta_series, track_name, 'rna_seq', ontology, 'delta')


class SpliceSiteUsageTrackGenerator(BaseTrackGenerator):
    """Generates splice site usage tracks for variants."""

    def __init__(self, bedgraph_writer: BedGraphWriter):
        super().__init__(bedgraph_writer)

    def generate_all_tracks(self, variant, interval, scores, ontology: str) -> list[str]:
        """Generate reference, alternate, and delta tracks for all splice site usage."""
        if not hasattr(scores.reference, 'splice_sites'):
            return []

        generated_files: list[str] = []

        for index in range(scores.reference.splice_sites.num_tracks):
            track_name = scores.reference.splice_sites.names[index]
            track_strand = scores.reference.splice_sites.strands[index]
            full_track_name = f'Splice Site Usage {track_name} {track_strand} {ontology}'

            # Generate all three track types
            ref_file = self._generate_reference_track(variant, interval, scores, index, full_track_name, ontology)
            alt_file = self._generate_alternate_track(variant, interval, scores, index, full_track_name, ontology)
            delta_file = self._generate_delta_track(variant, interval, scores, index, full_track_name, ontology)

            generated_files.extend([ref_file, alt_file, delta_file])

        return generated_files

    def _generate_reference_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate reference sequence track."""
        ref_series = self._get_values_array(scores.reference.splice_sites.values, index)
        return self.writer.write_bedgraph(
            variant, interval, ref_series, track_name, 'splice_site_usage', ontology, 'reference'
        )

    def _generate_alternate_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate alternate sequence track with indel realignment."""
        alt_raw = [val[index] for val in scores.alternate.splice_sites.values]
        alt_series = self._process_track_values(variant, interval, alt_raw)
        return self.writer.write_bedgraph(
            variant, interval, alt_series, track_name, 'splice_site_usage', ontology, 'alternate'
        )

    def _generate_delta_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate delta (difference) track."""
        ref_series = self._get_values_array(scores.reference.splice_sites.values, index)
        alt_raw = [val[index] for val in scores.alternate.splice_sites.values]
        alt_series = self._process_track_values(variant, interval, alt_raw)
        delta_series = np.subtract(alt_series, ref_series)
        return self.writer.write_bedgraph(
            variant, interval, delta_series, track_name, 'splice_site_usage', ontology, 'delta'
        )


class SpliceSiteTrackGenerator(BaseTrackGenerator):
    """Generates splice site tracks for variants."""

    def __init__(self, bedgraph_writer: BedGraphWriter):
        super().__init__(bedgraph_writer)

    def generate_all_tracks(self, variant, interval, scores, ontology: str) -> list[str]:
        """Generate reference, alternate, and delta tracks for all splice sites."""
        if not hasattr(scores.reference, 'splice_sites'):
            return []

        generated_files: list[str] = []

        for index in range(scores.reference.splice_sites.num_tracks):
            track_name = scores.reference.splice_sites.names[index]
            track_strand = scores.reference.splice_sites.strands[index]
            full_track_name = f'Splice Sites {track_strand} {track_name}'

            # Generate all three track types
            ref_file = self._generate_reference_track(variant, interval, scores, index, full_track_name, ontology)
            alt_file = self._generate_alternate_track(variant, interval, scores, index, full_track_name, ontology)
            delta_file = self._generate_delta_track(variant, interval, scores, index, full_track_name, ontology)

            generated_files.extend([ref_file, alt_file, delta_file])

        return generated_files

    def _generate_reference_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate reference sequence track."""
        ref_series = self._get_values_array(scores.reference.splice_sites.values, index)
        return self.writer.write_bedgraph(
            variant, interval, ref_series, track_name, 'splice_sites', ontology, 'reference'
        )

    def _generate_alternate_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate alternate sequence track with indel realignment."""
        alt_raw = [val[index] for val in scores.alternate.splice_sites.values]
        alt_series = self._process_track_values(variant, interval, alt_raw)
        return self.writer.write_bedgraph(
            variant, interval, alt_series, track_name, 'splice_sites', ontology, 'alternate'
        )

    def _generate_delta_track(self, variant, interval, scores, index: int, track_name: str, ontology: str) -> str:
        """Generate delta (difference) track."""
        ref_series = self._get_values_array(scores.reference.splice_sites.values, index)
        alt_raw = [val[index] for val in scores.alternate.splice_sites.values]
        alt_series = self._process_track_values(variant, interval, alt_raw)
        delta_series = np.subtract(alt_series, ref_series)
        return self.writer.write_bedgraph(
            variant, interval, delta_series, track_name, 'splice_sites', ontology, 'delta'
        )

rc_table = str.maketrans("ACGTacgt", "TGCAtgca")

def reverse_complement(seq):
    return seq.translate(rc_table)[::-1]

def extract_splice_motif(chrom, start, end, strand, genome_fasta, variant=None):
    """
    Extract splice motif, showing variant effects on splice sites.

    Args:
        chrom: chromosome name
        start, end: BED 0-based coordinates of junction
        strand: '+' or '-'
        genome_fasta: pyfaidx.Fasta object
        variant: genome.Variant object (optional)

    Returns:
        Motif string like "GT/AG" or "AT/AG" if variant affects donor site
    """
    if genome_fasta is None:
        return "unknown"

    try:
        # Get reference sequences
        if strand == '+':
            donor_seq = genome_fasta[chrom][start:start+2].seq.upper()
            acceptor_seq = genome_fasta[chrom][end-2:end].seq.upper()
        else:  # negative strand - donor and acceptor are swapped and RC'd
            donor_seq = reverse_complement(genome_fasta[chrom][end-2:end].seq).upper()
            acceptor_seq = reverse_complement(genome_fasta[chrom][start:start+2].seq).upper()

        # Apply variant if it affects the splice sites
        if variant is not None and variant.chromosome == chrom:
            variant_pos_0based = variant.position - 1  # Convert 1-based to 0-based

            # For positive strand
            if strand == '+':
                # Check donor site (first 2 bases after start)
                if start <= variant_pos_0based < start + 2:
                    ref_base = variant.reference_bases.upper()
                    alt_base = variant.alternate_bases.upper()
                    pos_in_motif = variant_pos_0based - start
                    if donor_seq[pos_in_motif] == ref_base:
                        donor_list = list(donor_seq)
                        donor_list[pos_in_motif] = alt_base
                        donor_seq = ''.join(donor_list)

                # Check acceptor site (last 2 bases before end)
                elif end - 2 <= variant_pos_0based < end:
                    ref_base = variant.reference_bases.upper()
                    alt_base = variant.alternate_bases.upper()
                    pos_in_motif = variant_pos_0based - (end - 2)
                    if acceptor_seq[pos_in_motif] == ref_base:
                        acceptor_list = list(acceptor_seq)
                        acceptor_list[pos_in_motif] = alt_base
                        acceptor_seq = ''.join(acceptor_list)

            # For negative strand - more complex coordinate handling
            else:
                # For negative strand, we need to check the original (non-RC) sequence
                # because variants are typically called on the forward strand
                orig_donor_seq = genome_fasta[chrom][end-2:end].seq.upper()
                orig_acceptor_seq = genome_fasta[chrom][start:start+2].seq.upper()

                # Check donor region (end-2:end in original coordinates)
                if end - 2 <= variant_pos_0based < end:
                    ref_base = variant.reference_bases.upper()
                    alt_base = variant.alternate_bases.upper()
                    pos_in_orig = variant_pos_0based - (end - 2)
                    if orig_donor_seq[pos_in_orig] == ref_base:
                        donor_list = list(orig_donor_seq)
                        donor_list[pos_in_orig] = alt_base
                        # Recompute reverse complement with variant
                        donor_seq = reverse_complement(''.join(donor_list)).upper()

                # Check acceptor region (start:start+2 in original coordinates)
                elif start <= variant_pos_0based < start + 2:
                    ref_base = variant.reference_bases.upper()
                    alt_base = variant.alternate_bases.upper()
                    pos_in_orig = variant_pos_0based - start
                    if orig_acceptor_seq[pos_in_orig] == ref_base:
                        acceptor_list = list(orig_acceptor_seq)
                        acceptor_list[pos_in_orig] = alt_base
                        # Recompute reverse complement with variant
                        acceptor_seq = reverse_complement(''.join(acceptor_list)).upper()

        return f"{donor_seq}/{acceptor_seq}"

    except (KeyError, IndexError, ValueError) as e:
        print(f"Error in extract_splice_motif: {e}")  # For debugging
        return "unknown"

class JunctionTrackGenerator:
    """Generates BED tracks for splice junction visualization.

    Creates BED12 format files suitable for sashimi plot visualization
    in genome browsers, with junction arcs and expression values.
    """

    def __init__(self, bedgraph_writer: BedGraphWriter, genome_fasta_path: str):
        self.writer = bedgraph_writer
        self.genome_fasta = Fasta(genome_fasta_path) if genome_fasta_path else None

    def generate_junction_bed_tracks(self, variant, interval, scores, ontology: str) -> list[str]:
        """Generate BED files for junction visualization from JunctionData.
                Creates BED12 format files with junction data suitable for
        genome browser sashimi plot visualization.

        Args:
            variant: Variant being analyzed
            interval: Genomic interval
            scores: AlphaGenome prediction scores containing junction data
            ontology: Ontology term for file organization

        Returns:
            List of paths to generated BED files

        Note:
            Generated files use BED12 format with:
            - Block structure for junction visualization
            - Score values scaled for line thickness
            - Color coding by track type
        """
        generated_files: list[str] = []

        if not hasattr(scores.reference, 'splice_junctions'):
            return generated_files

        junction_data = scores.reference.splice_junctions

        # Generate tracks for each tissue/track in metadata
        for track_index in range(junction_data.num_tracks):
            track_name = junction_data.metadata.iloc[track_index]['name']

            # Generate reference junction track
            ref_bed_file = self._generate_junction_bed_track(
                variant, interval, junction_data, track_index, track_name, 'reference', ontology
            )
            generated_files.append(ref_bed_file)

            # Generate alternate junction track if available
            if hasattr(scores.alternate, 'splice_junctions'):
                alt_junction_data = scores.alternate.splice_junctions
                alt_bed_file = self._generate_junction_bed_track(
                    variant, interval, alt_junction_data, track_index, track_name, 'alternate', ontology
                )
                generated_files.append(alt_bed_file)

        return generated_files

    def _generate_junction_bed_track(
            self, variant, interval, junction_data, track_index: int, track_name: str, track_type: str, ontology: str
    ) -> str:
        """Generate a single BED track file for junctions."""
        output_path = self.writer.get_output_path(variant, track_name, track_type, ontology, 'junctions')
        threshold = 0.001  # Minimum score to include junction
        with to_anypath(output_path).open('w') as f:
            # Process each junction
            for junction_idx, junction in enumerate(junction_data.junctions):
                score_value = junction_data.values[junction_idx, track_index]

                # Skip low-value junctions
                if score_value < threshold or np.isnan(score_value):
                    continue

                # Scale score significantly for visibility
                bed_score = min(1000, max(1, int(score_value * 10000)))

                # Junction coordinates
                chrom = junction.chromosome
                start = junction.start
                end = junction.end
                strand = junction.strand

                # Extract splice motif with variant information
                motif = "unknown"
                if self.genome_fasta:
                    try:
                        motif = extract_splice_motif(chrom, start, end, strand, self.genome_fasta, variant)
                    except (KeyError, IndexError, ValueError) as e:
                        print(f"Error extracting motif for {chrom}:{start}-{end}: {e}")
                        motif = "unknown"

                # Create junction ID that will be displayed as label
                junction_id = f'motif={motif};uniquely_mapped={int(bed_score)}'

                # Write simple 6-column BED format line
                bed_line = '\t'.join(
                    [
                        chrom,  # chromosome
                        str(start),  # chromStart
                        str(end),  # chromEnd
                        junction_id,  # name (motif and score)
                        str(bed_score),  # score
                        strand,  # strand
                    ]
                )

                f.write(bed_line + '\n')

        return output_path



def process_variant_with_globals(args):
    """
    Worker helper for multiprocessing: reconstructs writers in child process.

    Args tuple:
        (variant_prediction, variant_obj, interval, ontology, (var_file, output_root), genome_fasta_path)

    Returns:
        List of generated file paths.
    """
    variant_prediction, var, interval, ontology, writer_args, genome_fasta_path = args

    # Reconstruct the writers inside the worker process
    var_file, output_root = writer_args
    bedgraph_writer = BedGraphWriter(var_file, output_root, ontology)

    # Reconstruct the track generators
    track_generator = SpliceSiteTrackGenerator(bedgraph_writer)
    rna_track_generator = RNAseqTrackGenerator(bedgraph_writer)
    junction_track_generator = JunctionTrackGenerator(bedgraph_writer, genome_fasta_path)
    usage_track_generator = SpliceSiteUsageTrackGenerator(bedgraph_writer)
    print(f'Processing variant: {var!s} in interval {interval.chromosome}:{interval.start}-{interval.end}')

    generated_files = []
    generated_files.extend(track_generator.generate_all_tracks(var, interval, variant_prediction, ontology))
    generated_files.extend(rna_track_generator.generate_all_tracks(var, interval, variant_prediction, ontology))
    generated_files.extend(
        usage_track_generator.generate_all_tracks(var, interval, variant_prediction, ontology)
    )
    generated_files.extend(
        junction_track_generator.generate_junction_bed_tracks(var, interval, variant_prediction, ontology)
    )

    return generated_files


def main(var_file: str, output_root: str, ontologies: list[str], genome_fasta_path: str) -> list[str] | None:
    """Main function to process variants and generate genomic tracks.

    Orchestrates the entire pipeline: loads variants, filters by significance,
    generates predictions using AlphaGenome API, and creates BedGraph/BED tracks.

    Args:
        var_file: Path to TSV file with variant data (CHROM, POS, REF, ALT columns)
        output_root: Root directory for output files
        ontologies: List of ontology terms to process (e.g., ['UBERON:0001134'])

    Steps:
        1. Load variants.
        2. Single scorer pre-filter by splice site usage above THRESHOLD.
        3. For each ontology: batch prediction + track generation (parallel).
        4. Write summary TSV + generated tracks list.

    Returns:
        List of all generated track paths, or None if no variants pass the filter.
    """
    model = dna_client.create(api_key)
    variants = load_variants_table(var_file)
    significant_results: pd.DataFrame | None = None

    print(f'Loaded {len(variants)} variants from {var_file!s}.')
    print(f'Using ontology terms: {ontologies!s} with threshold {THRESHOLD}.')
    # Initialize counters and lists
    sig_results_counter = 0
    sig_var_counter_dict: dict[tuple[str, int], int] = {}

    # Create DataFrame to store variants to score
    variants_df = pd.DataFrame(columns=['interval', 'variant', 'ontology'])

    # Pre-filter variants based on significance scores
    for var in variants:
        interval = var.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
        variant_scores = model.score_variant(
            interval=interval,
            variant=var,
            variant_scorers=[variant_scorers.RECOMMENDED_VARIANT_SCORERS['SPLICE_SITE_USAGE']],
        )

        tidied_scores = variant_scorers.tidy_scores(
            [variant_scores],
            match_gene_strand=True,
        )
        filtered_scores = tidied_scores[
            (tidied_scores['ontology_curie'].isin(ontologies)) &
            (tidied_scores['raw_score'].values >= THRESHOLD)
            ]

        # If there are no scores above the threshold, skip to the next variant
        if filtered_scores.empty:
            print(f'No scores above threshold for variant {var}.')
            continue

        # Track significant results
        key = (var.chromosome, var.position)
        sig_var_counter_dict[key] = sig_var_counter_dict.get(key, 0) + 1
        sig_results_counter += 1

        if significant_results is None:
            significant_results = filtered_scores
        else:
            significant_results = pd.concat([significant_results, filtered_scores], ignore_index=True)

        # Create rows for each ontology-variant combination
        for ontology in filtered_scores['ontology_curie'].unique():
            new_row = pd.DataFrame({
                'interval': [interval],
                'variant': [var],
                'ontology': [ontology]
            })
            variants_df = pd.concat([variants_df, new_row], ignore_index=True)

    if variants_df.empty:
        print('No variants to score after filtering. Exiting.')
        return None


    # Process each ontology
    all_generated_files = []
    batch_size = 10
    for ontology in ontologies:
        # Initialize track generation components
        bedgraph_writer = BedGraphWriter(var_file, output_root, ontology)

        # Filter variants for this specific ontology
        ontology_variants = variants_df[variants_df['ontology'] == ontology]
        ontology_variants = ontology_variants.drop_duplicates(subset=['variant'], keep='first')

        if ontology_variants.empty:
            print(f'No variants for ontology {ontology}. Skipping.')
            continue

        # Process variants in batches
        ontology_files = []
        intervals_list = ontology_variants['interval'].tolist()
        variants_list = ontology_variants['variant'].tolist()

        for batch_start in range(0, len(intervals_list), batch_size):
            batch_end = min(batch_start + batch_size, len(intervals_list))
            batch_intervals = intervals_list[batch_start:batch_end]
            batch_variants = variants_list[batch_start:batch_end]
            print(
                f'Processing batch {batch_start // batch_size + 1}: '
                f'variants {batch_start + 1}-{batch_end} for ontology {ontology}'
            )

            # Get predictions for this batch
            variant_predictions = model.predict_variants(
                intervals=batch_intervals,
                variants=batch_variants,
                ontology_terms=[ontology],
                requested_outputs={
                    dna_client.OutputType.SPLICE_SITES,
                    dna_client.OutputType.SPLICE_SITE_USAGE,
                    dna_client.OutputType.RNA_SEQ,
                    dna_client.OutputType.SPLICE_JUNCTIONS,
                },
                max_workers=5,
            )

            # Pass writer arguments instead of the objects themselves
            writer_args = (var_file, output_root)
            variant_args = list(
                zip(
                    variant_predictions,
                    batch_variants,
                    batch_intervals,
                    [ontology] * len(variant_predictions),
                    [writer_args] * len(variant_predictions),
                    [genome_fasta_path] * len(variant_predictions),  # Add this line
                    strict=False,
                    )
            )

            num_processes = min(mp.cpu_count(), len(variant_args))
            print(f'Using {num_processes} processes for batch processing')

            with mp.Pool(
                processes=num_processes,
            ) as pool:
                results = list(pool.imap(process_variant_with_globals, variant_args))

            # Flatten batch results and add to ontology files
            batch_files = [file for sublist in results for file in sublist]
            ontology_files.extend(batch_files)

            # Clear memory between batches
            del variant_predictions
            del variant_args
            del results
            del batch_files

            print(f'Completed batch {batch_start // batch_size + 1} for ontology {ontology}')

        all_generated_files.extend(ontology_files)
        print(f'Generated {len(ontology_files)} track files for ontology {ontology} in {bedgraph_writer.bedgraph_dir}')

        # Clear ontology-specific data to free memory between ontologies
        del bedgraph_writer
        del ontology_files

    # Write significant results
    if significant_results is not None:
        buffer = io.StringIO()
        significant_results.to_csv(buffer, sep='\t', index=False)
        buffer.seek(0)
        with to_anypath(f'{output_root}.tsv').open('w') as handle:
            handle.write(buffer.read())
        buffer.close()
        print(
            f'{sig_results_counter} out of {len(variants)} variants '
            f'had significant scores above the threshold {THRESHOLD}.'
        )
    else:
        print('No significant results found.')
    if all_generated_files:
        generated_tracks_path = f'{output_root}/generated_tracks.txt'
        with to_anypath(generated_tracks_path).open('w') as f:
            for file_path in all_generated_files:
                f.write(f'{file_path}\n')
    return all_generated_files



if __name__ == '__main__':
    parser = ArgumentParser(description='Generate BedGraph tracks for splice site variants')
    parser.add_argument('--var_file', help='Path to variant TSV file', required=True)
    parser.add_argument('--output_root', help='Root output directory', required=True)
    parser.add_argument(
        '--ontology', nargs='+', default=['UBERON:0001134', 'UBERON:0002113'] , help='Ontology terms'
    )
    parser.add_argument('--genome_fasta', help='Path to genome FASTA file (optional)', default="hg38.fa")
    args = parser.parse_args()
    main(args.var_file, args.output_root, args.ontology,args.genome_fasta)
