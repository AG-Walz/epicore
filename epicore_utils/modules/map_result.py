"""
Assigns each peptide in the evidence files its consensus sequence,
the total intensity of that core epitope and the relative core intensity.
"""

import warnings
import pandas as pd
import polars as pl
from typing import Sequence

warnings.simplefilter(action="ignore", category=pd.errors.PerformanceWarning)
import logging

logger = logging.getLogger(__name__)
from epicore_utils.modules.parse_input import (
    read_entire_id_output,
    read_evidence_files,
)


def aggregate_series(series: pd.Series, delimiter: str) -> str:
    """Aggregate the series.

    Args:
        series: A pandas series.
        delimiter: The delimiter of the evidence file.

    Returns:
        A aggregated version of the pandas series. If all elements of the
        series are the same, only the first element is returned. If the
        elements differ from each other a list of all elements is returned
        as a string.
    """
    series = series.fillna("nan")
    if series.name in [
        "start",
        "end",
        "accession",
        "whole_epitopes_all",
        "proteome_occurrence",
    ]:
        series = series.astype(str)
        return delimiter.join(series)
    elif len(set(series)) == 1:
        return series.iloc[0]
    else:
        series = series.astype(str)
        return delimiter.join(series)


def explode_peptides(
    protein_df: pd.DataFrame, columns: list[str], delimiter: str
) -> pd.DataFrame:
    """Reformat protein_df so every evidence file row is represented by one row.

    Args:
        protein_df: A pandas dataframe containing one protein per row.
        columns: The columns with one value per peptide occurrence.
        delimiter: The delimiter that separates multiple entries in one column.

    Returns:
        A pandas dataframe with the peptide_index as index. The values of all
        peptide occurrences are sorted by accession and start position and
        joined by the delimiter.
    """
    columns = ["start"] + columns + ["peptide_index"]
    peptides_df = protein_df[["accession"] + columns].explode(columns)
    peptides_df["peptide_index"] = (
        peptides_df["peptide_index"]
        .str.replace("[", "")
        .str.replace("]", "")
        .str.replace(" ", "")
        .str.split(",")
    )
    peptides_df = peptides_df.explode(["peptide_index"])
    peptides_df["start"] = peptides_df["start"].astype(int)
    peptides_df = peptides_df.sort_values(by=["accession", "start"])
    peptides_df["start"] = peptides_df["start"].astype(str)
    return peptides_df.groupby("peptide_index").agg(delimiter.join)


def map_evidence_files(
    evidence_files: Sequence[str], protein_df: pd.DataFrame, delimiter: str
) -> list[pl.DataFrame]:
    """Add the epitopes to the unchanged rows of each evidence file.

    Args:
        evidence_files: The paths to the evidence files, in the order in which
            they were parsed.
        protein_df: A pandas dataframe containing one protein per row.
        delimiter: The delimiter that separates multiple entries in one column
            in the evidence file.

    Returns:
        One dataframe per evidence file with all its rows and three additional
        columns, which are empty for rows without an epitope.
    """
    epitope_columns = {
        "whole_epitopes_all": "entire_epitope_sequence",
        "consensus_epitopes_all": "consensus_epitope_sequence",
        "proteome_occurrence": "proteome_occurrence",
    }
    epitopes_df = explode_peptides(protein_df, list(epitope_columns), delimiter)
    epitopes_df = pl.DataFrame(
        {"peptide_index": epitopes_df.index.to_list()}
        | {name: epitopes_df[col].to_list() for col, name in epitope_columns.items()},
        schema_overrides={name: pl.String for name in epitope_columns.values()},
    ).with_columns(pl.col("peptide_index").cast(pl.Int64))

    return [
        evidence_df.drop(epitope_columns.values(), strict=False)
        .join(epitopes_df, on="peptide_index", how="left", maintain_order="left")
        .drop("peptide_index")
        for evidence_df in read_evidence_files(evidence_files)
    ]


def count_epitopes(
    evidence_files: Sequence[str],
    protein_df: pd.DataFrame,
    sample_column: str,
    condition_column: str,
) -> pd.DataFrame:
    """Count the unique consensus epitopes of each sample.

    Args:
        evidence_files: The paths to the evidence files.
        protein_df: A pandas dataframe containing one protein per row.
        sample_column: The header of the column containing the sample
            information.
        condition_column: The header of the column containing the condition
            information.

    Returns:
        A pandas dataframe with the number of unique pairs of whole and
        consensus sequence for each sample and condition in the evidence files.
    """
    samples_df = pl.concat(
        evidence_df.select(
            pl.col(sample_column).cast(pl.String).alias("sample"),
            pl.col(condition_column).cast(pl.String).alias("condition"),
        )
        for evidence_df in read_evidence_files(evidence_files)
    ).unique(maintain_order=True)

    group_columns = {
        "grouped_peptides_sample": "sample",
        "grouped_peptides_condition": "condition",
    }
    epitope_columns = ["whole_epitopes", "consensus_epitopes"]
    epitopes_df = (
        protein_df[epitope_columns + list(group_columns)]
        .explode(epitope_columns + list(group_columns))
        .explode(list(group_columns))
        .drop_duplicates()
        .rename(columns=group_columns)
    )
    n_epitopes = epitopes_df.groupby(["sample", "condition"]).size().to_dict()
    samples = samples_df.rows()
    return pd.DataFrame(
        [(*sample, n_epitopes.get(sample, 0)) for sample in samples],
        columns=["sample", "condition", "consensus_epitopes"],
    )


def map_pep_core(
    evidence_file: str,
    protein_df: pd.DataFrame,
    seq_column: str,
    protacc_column: str,
    start_column: str,
    end_column: str,
    intensity_column: str,
    delimiter: str,
    mod_pattern: str,
    proteome_dict: dict[str, str],
) -> pd.DataFrame:
    """Map computed consensus epitope groups to the input evidence_file.

    Args:
        evidence_file: The string of the path to the evidence file.
        protein_df: A pandas dataframe containing one protein per row.
        seq_column: The string of the header of the column containing
            peptide sequence information in the evidence file.
        protacc_column: The string of the header of the column containing
            protein accession information in the evidence file.
        start_column: The string of the header of the column containing the
            start positions of peptides in proteins.
        end_column: The string of the header of the column containing the end
            position of peptides in proteins.
        intensity_column: The string of the header of the column containing
            intensity information in the evidence file.
        delimiter: The delimiter that separates multiple entries in one column
            in the evidence file.
        mod_pattern: A comma separated string with delimiters for peptide
            modifications

    Returns:
        The evidence_file with four additional columns containing the whole and
        core sequence and total and relative intensity of each consensus
        epitope group, to which the peptide of the row belongs.

    Raises:
        Exception: If the mappings are contradictory.
    """

    # read in entire evidence file
    evidence_file_df = read_entire_id_output(evidence_file, False)
    in_cols = evidence_file_df.columns.values

    columns = [
        "end",
        "whole_epitopes_all",
        "consensus_epitopes_all",
        "proteome_occurrence",
    ]
    if intensity_column:
        columns[1:1] = ["intensity"]
        columns[-1:-1] = ["core_epitopes_intensity_all", "relative_core_intensity_all"]

    protein_df = explode_peptides(protein_df, columns, delimiter)

    # prepare peptide_df
    if ("start" in evidence_file_df.columns) and (
        end_column in evidence_file_df.columns
    ):
        evidence_file_df = evidence_file_df.drop(
            columns=["start", "end", protacc_column]
        )
    else:
        evidence_file_df = evidence_file_df.drop(columns=[protacc_column])
    evidence_file_df["index"] = evidence_file_df.reset_index()["index"].astype(str)

    # merge dataframes on peptide index, use the input columns
    evidence_file_df = evidence_file_df.reset_index()
    protein_df = protein_df.reset_index()
    evidence_file_df = pd.merge(
        evidence_file_df,
        protein_df,
        left_on=["index"],
        right_on=["peptide_index"],
        how="right",
    )
    rename = {
        "whole_epitopes_all": "entire_epitope_sequence",
        "consensus_epitopes_all": "consensus_epitope_sequence",
        "sequence": seq_column,
        "accession": protacc_column,
    }
    if intensity_column:
        rename["intensity"] = intensity_column
    evidence_file_df = evidence_file_df.rename(columns=rename)
    drop_cols = ["index", "peptide_index"]
    evidence_file_df = evidence_file_df.drop(drop_cols, axis=1)
    evidence_file_df.columns = evidence_file_df.columns.str.replace(
        r"_y$", "", regex=True
    )

    # sort the dataframe columns so they match the input order
    out_cols = list(in_cols) + [
        col for col in evidence_file_df.columns.values if col not in in_cols
    ]
    evidence_file_df = evidence_file_df[out_cols].rename(columns=rename)
    if intensity_column:
        evidence_file_df = evidence_file_df.rename(
            columns={
                "core_epitopes_intensity_all": "consensus_epitope_intensity",
                "relative_core_intensity_all": "relative_consensus_epitope_intensity",
            }
        )

    evidence_file_df = evidence_file_df.drop(columns="level_0")
    return evidence_file_df


def gen_epitope_df(protein_df: pd.DataFrame) -> pd.DataFrame:
    """Generate dataframe that has one consensus sequence per row.

    Args:
        protein_df: A pandas dataframe containing one protein per row.

    Returns:
        A pandas dataframe containing one consensus sequence per row.
    """
    # include intensity columns if present
    if ("core_epitopes_intensity" not in protein_df.columns) and (
        "relative_core_intensity" not in protein_df.columns
    ):
        cols = [
            "whole_epitopes",
            "consensus_epitopes",
            "landscape",
            "grouped_peptides_sequence",
            "grouped_peptides_sample",
            "grouped_peptides_condition",
            "grouped_peptides_start",
            "grouped_peptides_end",
            "core_epitopes_start",
            "core_epitopes_end",
        ]
    else:
        cols = [
            "whole_epitopes",
            "consensus_epitopes",
            "landscape",
            "grouped_peptides_sequence",
            "relative_core_intensity",
            "core_epitopes_intensity",
        ]

    cols_acc = cols + ["accession"]

    # separate each consensus sequence in one row
    protein_df_long = protein_df[cols_acc].explode(cols)
    protein_df_long = protein_df_long.astype(str)

    # remove duplicate consensus sequences
    protein_df_long = protein_df_long.drop_duplicates()

    epitopes_grouped_df = protein_df_long.groupby(cols)
    epitopes_grouped_df = epitopes_grouped_df.agg(
        {"accession": lambda x: ",".join(x)}
    ).reset_index()

    logger.info(
        f'{len(epitopes_grouped_df.drop_duplicates(["whole_epitopes","consensus_epitopes"]))} unique epitopes were computed.'
    )

    return epitopes_grouped_df
