"""The sample name must come from the caller, not from the input path's shape.

IRMA's READ_COUNTS.txt sits at a different depth under the two nf-flu output
layouts, so recovering the sample name positionally gave the wrong answer for
one of them.
"""
import textwrap

import pandas as pd

from pileup_tools.mixture_detector import MixtureDetector

# Phase 4 is IRMA's primary assembly, phase 5 the secondary; the detector
# compares read counts between them per segment.
READ_COUNTS = textwrap.dedent("""\
    Record\tReads\tPatterns\tPairsAndWidows
    1-initial\t342469\tNA\tNA
    2-failQC\t0\tNA\tNA
    2-passQC\t342469\t342469\tNA
    3-nomatch\t64042\t64042\tNA
    3-match\t274125\t274125\t0
    4-A_HA_H5\t51371\t51371\t0
    4-A_NA_N1\t7784\t7784\t0
    5-A_HA_H3\t102\t102\t0
    5-A_NA_N2\t14\t14\t0
    """)


def _read_counts_at(tmp_path, *parts):
    path = tmp_path.joinpath(*parts)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(READ_COUNTS)
    return path


# The stage layout puts the sample two directories up from READ_COUNTS.txt and
# the sample layout puts 'irma' there, which is what the old guess returned.
def test_sample_name_is_recorded_whatever_the_input_path_looks_like(tmp_path):
    layouts = {
        'stage': ('irma', 'SAMPLE-1', 'tables', 'READ_COUNTS.txt'),
        'sample': ('SAMPLE-1', 'irma', 'tables', 'READ_COUNTS.txt'),
    }

    for layout, parts in layouts.items():
        read_counts = _read_counts_at(tmp_path / layout, *parts)
        csv_path = tmp_path / layout / 'out.csv'

        MixtureDetector(0.02).compute_mixtures(str(read_counts), str(csv_path), 'SAMPLE-1')

        assert pd.read_csv(csv_path)['sample_name'].tolist() == ['SAMPLE-1'], layout


def test_collect_csvs_writes_a_header_when_nothing_matches(tmp_path):
    output_path = tmp_path / 'summary.csv'

    MixtureDetector(0.02).collect_csvs(str(tmp_path / 'nothing' / '*.csv'), str(output_path))

    collected = pd.read_csv(output_path)
    assert collected.empty
    assert list(collected.columns) == MixtureDetector.COLUMN_NAMES


def test_collect_csvs_concatenates_what_it_finds(tmp_path):
    for sample in ('S1', 'S2'):
        read_counts = _read_counts_at(tmp_path / sample, 'irma', sample, 'tables', 'READ_COUNTS.txt')
        MixtureDetector(0.02).compute_mixtures(
            str(read_counts), str(tmp_path / sample / f'{sample}_mixtures.csv'), sample)

    output_path = tmp_path / 'summary.csv'
    MixtureDetector(0.02).collect_csvs(str(tmp_path / '*' / '*_mixtures.csv'), str(output_path))

    assert sorted(pd.read_csv(output_path)['sample_name']) == ['S1', 'S2']
