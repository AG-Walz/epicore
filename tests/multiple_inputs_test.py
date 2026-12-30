import logging

import pandas as pd
import pytest
from click.testing import CliRunner

from epicore_utils.epicore_main import main
from epicore_utils.modules.parse_input import proteome_to_dict

PROTEIN_A = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV"
PROTEIN_B = "GDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQT"
HEADER = "sequence\taccessions\tstart\tend\tscore\tsample\tcondition\n"
EPITOPE_COLUMNS = [
    "entire_epitope_sequence",
    "consensus_epitope_sequence",
    "proteome_occurrence",
]


def row(protein, accessions, start, end, score, sample, condition):
    starts, ends = (
        ";".join([str(pos)] * len(accessions.split(";"))) for pos in (start, end)
    )
    peptide = protein[start : end + 1]
    values = [peptide, accessions, starts, ends, score, sample, condition]
    return "\t".join(values) + "\n"


ROWS_ONE = [
    row(PROTEIN_B, "B", 20, 33, "8.13619e07", "S1", "X"),
    row(PROTEIN_A, "missing;A", 2, 14, "0.10", "S1", "X"),
    row(PROTEIN_B, "missing", 1, 12, "NA", "S1", "X"),
    row(PROTEIN_A, "A", 3, 15, "", "S1", "X"),
]
ROWS_TWO = [
    row(PROTEIN_A, "A", 3, 15, "1", "S1", "Y"),
    row(PROTEIN_A, "A", 3, 15, "2.50", "S2", "X"),
    row(PROTEIN_B, "missing", 1, 12, "1e-3", "S3", "X"),
]


def write(path, content):
    path.parent.mkdir(exist_ok=True)
    path.write_text(content)
    return path


def run(tmp_path, evidence_files, *args, proteomes=None, positions=True, out="out"):
    if proteomes is None:
        proteome = f">A\n{PROTEIN_A}\n>B\n{PROTEIN_B}\n"
        proteomes = [write(tmp_path / "proteome.fasta", proteome)]
    out_dir = tmp_path / out
    command = [f"--reference_proteome={proteome}" for proteome in proteomes]
    command += ["--out_dir", str(out_dir), "generate-epicore-csv"]
    command += [f"--evidence_file={evidence_file}" for evidence_file in evidence_files]
    command += ["--seq_column", "sequence", "--protacc_column", "accessions"]
    command += ["--sample_column", "sample", "--condition_column", "condition"]
    command += ["--delimiter", ";", *args]
    if positions:
        command += ["--start_column", "start", "--end_column", "end"]
    result = CliRunner().invoke(main, command)
    if result.exception:
        raise result.exception
    return out_dir


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


@pytest.fixture
def evidence_files(tmp_path):
    return [
        write(tmp_path / "one" / "peptides.tsv", HEADER + "".join(ROWS_ONE)),
        write(tmp_path / "two" / "peptides.tsv", HEADER + "".join(ROWS_TWO)),
    ]


@pytest.mark.parametrize("positions", [True, False])
def test_several_files_equal_merged_file(tmp_path, evidence_files, positions):
    merged = write(tmp_path / "merged.tsv", HEADER + "".join(ROWS_ONE + ROWS_TWO))
    several_dir = run(tmp_path, evidence_files, positions=positions)
    merged_dir = run(tmp_path, [merged], positions=positions, out="out_merged")
    for name in ["epitopes.csv", "epicore_result.csv", "epitopes_per_sample.csv"]:
        assert (several_dir / name).read_text() == (merged_dir / name).read_text()


def test_mapping_keeps_input(tmp_path, evidence_files):
    out_dir = run(tmp_path, evidence_files, "--mapping")
    assert sorted(path.name for path in out_dir.glob("pep_cores_mapping*")) == [
        "pep_cores_mapping_1_peptides.tsv",
        "pep_cores_mapping_2_peptides.tsv",
    ]
    for number, evidence_file in enumerate(evidence_files, 1):
        mapped = read(out_dir / f"pep_cores_mapping_{number}_peptides.tsv")
        assert list(mapped.columns[-3:]) == EPITOPE_COLUMNS
        assert mapped.drop(columns=EPITOPE_COLUMNS).equals(read(evidence_file))
        without_epitope = mapped["accessions"] == "missing"
        assert (mapped.loc[without_epitope, EPITOPE_COLUMNS] == "").all(axis=None)
        assert (mapped.loc[~without_epitope, EPITOPE_COLUMNS] != "").all(axis=None)

    mapped = read(out_dir / "pep_cores_mapping_1_peptides.tsv")
    assert mapped["entire_epitope_sequence"].to_list() == [
        PROTEIN_B[20:34],
        PROTEIN_A[2:16],
        "",
        PROTEIN_A[2:16],
    ]
    assert mapped["proteome_occurrence"][0] == f"B:{PROTEIN_B[20:34]}:20-33"


def test_one_file_keeps_output_names(tmp_path, evidence_files):
    out_dir = run(tmp_path, evidence_files[:1], "--mapping")
    names = {path.name for path in out_dir.iterdir()}
    assert {"pep_cores_mapping.tsv", "pep_cores_mapping_1_peptides.tsv"} <= names


def test_epitopes_per_sample(tmp_path, evidence_files):
    out_dir = run(tmp_path, evidence_files)
    assert (out_dir / "epitopes_per_sample.csv").read_text() == (
        "sample,condition,consensus_epitopes\nS1,X,2\nS1,Y,1\nS2,X,1\nS3,X,0\n"
    )


@pytest.mark.parametrize("positions", [True, False])
def test_some_files_without_peptides(tmp_path, evidence_files, positions):
    empty = write(tmp_path / "empty.tsv", HEADER)
    files = [evidence_files[0], empty, evidence_files[1]]
    out_dir = run(tmp_path, files, "--mapping", positions=positions)
    expected_dir = run(
        tmp_path, evidence_files, "--mapping", positions=positions, out="expected"
    )
    for name, expected in [
        ("epitopes.csv", "epitopes.csv"),
        ("pep_cores_mapping_1_peptides.tsv", "pep_cores_mapping_1_peptides.tsv"),
        ("pep_cores_mapping_3_peptides.tsv", "pep_cores_mapping_2_peptides.tsv"),
    ]:
        assert (out_dir / name).read_text() == (expected_dir / expected).read_text()
    mapped = read(out_dir / "pep_cores_mapping_2_empty.tsv")
    assert mapped.empty
    assert list(mapped.columns) == HEADER.split() + EPITOPE_COLUMNS


@pytest.mark.parametrize("n_files", [1, 2])
@pytest.mark.parametrize("rows", ["", ROWS_TWO[2]], ids=["header_only", "unmapped"])
@pytest.mark.parametrize("positions", [True, False])
def test_no_file_with_epitopes(tmp_path, n_files, rows, positions):
    files = [write(tmp_path / f"{i}.tsv", HEADER + rows) for i in range(n_files)]
    out_dir = run(tmp_path, files, "--mapping", "--html", "--QC", positions=positions)
    assert pd.read_csv(out_dir / "epitopes.csv").empty
    assert pd.read_csv(out_dir / "epicore_result.csv").empty
    assert (out_dir / "length_distributions.html").exists()
    assert (out_dir / "epitope_intensity_hist.html").exists()
    for number, file in enumerate(files, 1):
        mapped = read(out_dir / f"pep_cores_mapping_{number}_{file.stem}.tsv")
        assert mapped.drop(columns=EPITOPE_COLUMNS).equals(read(file))
    if n_files == 1:
        columns = read(out_dir / "pep_cores_mapping.tsv").columns
        assert set(HEADER.split() + EPITOPE_COLUMNS) <= set(columns)


def test_merge_proteomes(tmp_path, caplog):
    one = write(tmp_path / "one.fasta", f">A first\n{PROTEIN_A}\n>DECOY_A\nVRSLI\n")
    two = write(tmp_path / "two.fasta", f">A\n{PROTEIN_B}\n>B\n{PROTEIN_B}\n")
    with caplog.at_level(logging.WARNING):
        assert proteome_to_dict([one, one]) == {"A": PROTEIN_A}
        assert not caplog.records
        assert proteome_to_dict([one, two]) == {"A": PROTEIN_A, "B": PROTEIN_B}
    assert len(caplog.records) == 1
    assert "A has different sequences" in caplog.text


def test_several_proteomes(tmp_path, evidence_files):
    proteomes = [
        write(tmp_path / "a.fasta", f">A\n{PROTEIN_A}\n"),
        write(tmp_path / "b.fasta", f">B\n{PROTEIN_B}\n"),
    ]
    several_dir = run(tmp_path, evidence_files, proteomes=proteomes)
    one_dir = run(tmp_path, evidence_files, out="out_one")
    several, one = (path / "epitopes.csv" for path in (several_dir, one_dir))
    assert several.read_text() == one.read_text()


def test_missing_column_names_file(tmp_path, evidence_files):
    content = "sequence\taccessions\tstart\tend\nPEPTIDE\tA\t0\t6\n"
    evidence_files.append(write(tmp_path / "no_sample.tsv", content))
    with pytest.raises(Exception, match="sample does not exist .*no_sample.tsv"):
        run(tmp_path, evidence_files)
