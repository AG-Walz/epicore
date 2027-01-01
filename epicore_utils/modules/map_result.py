"""
Assigns each peptide in the evidence files its consensus sequence,
the total intensity of that core epitope and the relative core intensity.
"""

import warnings
import pandas as pd
from typing import Sequence, Union

warnings.simplefilter(action="ignore", category=pd.errors.PerformanceWarning)
import logging

logger = logging.getLogger(__name__)
from epicore_utils.modules.parse_input import read_entire_id_output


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


def map_pep_core(
    evidence_files: Union[str, Sequence[str]],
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
    """Map computed consensus epitope groups to the input evidence files.

    Args:
        evidence_files: The path or paths to the evidence files.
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
        The rows of all evidence files with four additional columns containing the whole and
        core sequence and total and relative intensity of each consensus
        epitope group, to which the peptide of the row belongs.

    Raises:
        Exception: If the mappings are contradictory.
    """

    # read in entire evidence files, files without peptides must not affect the data types
    if isinstance(evidence_files, str):
        evidence_files = [evidence_files]
    evidence_dfs = [read_entire_id_output(path, False) for path in evidence_files]
    evidence_dfs = [df for df in evidence_dfs if not df.empty] or evidence_dfs[:1]
    evidence_file_df = pd.concat(evidence_dfs, ignore_index=True)
    in_cols = evidence_file_df.columns.values

    if intensity_column:
        protein_df = protein_df[
            [
                "accession",
                "start",
                "end",
                "intensity",
                "whole_epitopes_all",
                "consensus_epitopes_all",
                "core_epitopes_intensity_all",
                "relative_core_intensity_all",
                "proteome_occurrence",
                "peptide_index",
            ]
        ]
    else:
        protein_df = protein_df[
            [
                "accession",
                "start",
                "end",
                "whole_epitopes_all",
                "consensus_epitopes_all",
                "proteome_occurrence",
                "peptide_index",
            ]
        ]

    # reformat protein_df so every peptide sequence is represented by one row
    if intensity_column:
        protein_df = protein_df.explode(
            [
                "start",
                "end",
                "intensity",
                "whole_epitopes_all",
                "consensus_epitopes_all",
                "core_epitopes_intensity_all",
                "relative_core_intensity_all",
                "proteome_occurrence",
                "peptide_index",
            ]
        )
    else:
        protein_df = protein_df.explode(
            [
                "start",
                "end",
                "whole_epitopes_all",
                "consensus_epitopes_all",
                "proteome_occurrence",
                "peptide_index",
            ]
        )

    # prepare protein_df
    protein_df["peptide_index"] = (
        protein_df["peptide_index"]
        .str.replace("[", "")
        .str.replace("]", "")
        .str.replace(" ", "")
        .str.split(",")
    )
    protein_df = protein_df.explode(["peptide_index"])
    protein_df["start"] = protein_df["start"].astype(int)
    protein_df = protein_df.sort_values(by=["accession", "start"])
    protein_df["start"] = protein_df["start"].astype(str)
    protein_df = protein_df.groupby("peptide_index").agg(delimiter.join)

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
