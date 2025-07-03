# %%
import numpy as np
import pandas as pd
import sqlite3

from tqdm import tqdm

from plotly_default import go  # for custom styling of plots
import plotly.colors as colors

import ast

from glob import glob

from Create_Raman_db import extract_elements

from Raman_helper_functions import find_peak_positions

# %%
# Matching parameters
prominence_threshold = 0.1
wavenumber_tolerance = 6
n_return = 10
consider_elements = True

# %%

# Custom function to check if all elements belong to the allowed list
def contains_only_allowed(value, allowed):
    if value is None:
        return False
    elements = set(value.split(", "))  # Split CSV into a set of elements
    allowed = allowed.replace(" ", "").removesuffix(
        ","
    )  # Remove spaces and trailing comma
    allowed_set = set(allowed.split(","))  # Convert allowed list to a set
    return elements.issubset(
        allowed_set
    )  # Check if all elements are in the allowed list


def calculate_score(
    ref_peaks: np.ndarray,
    ref_prominences: np.ndarray,
    measured_peaks: np.ndarray,
    measured_prominences: np.ndarray,
    x_tolerance=2,
    prominence_threshold=0.05,
    penalty=1.0,
    measured_range=(0.0, np.inf),
    ref_range=(0.0, np.inf),
) -> float:
    """Calculate a score for a reference spectrum based on how well it matches a measured spectrum.

    Args:
        ref_peaks (np.ndarray): Array of x coordinates of peaks in the reference spectrum
        ref_prominences (np.ndarray): Array of prominences for peaks in the reference spectrum
        measured_peaks (np.ndarray): Array of x coordinates of peaks in the measured spectrum
        measured_prominences (np.ndarray): Array of prominences for peaks in the measured spectrum
        x_tolerance (int, optional): Maximum shift in wavenumber for peaks to be considered the same. Defaults to 2 cm⁻¹.
        prominence_threshold (float, optional): Prominence threshold which the matching algorithm will only consider peaks above. Defaults to 0.05.
        penalty (float, optional): Scale factor for penalty if the measured spectrum does not contain a peak in the reference spectrum. Defaults to 1.0.

    Returns:
        float: Score for the reference spectrum
    """

    score = 0

    # Ignore peaks below the prominence threshold and outside of the range of overlap of the spectra
    within_overlap = (ref_peaks >= measured_range[0]) & (ref_peaks <= measured_range[1])

    filt_prominences = ref_prominences[
        (ref_prominences > prominence_threshold) & within_overlap
    ]
    filt_peaks = ref_peaks[(ref_prominences > prominence_threshold) & within_overlap]

    for ref_peak, ref_prominence in zip(filt_peaks, filt_prominences):

        # print(f"{ref_peak=}, {ref_prominence=}")

        matches = np.abs(measured_peaks - ref_peak) < x_tolerance

        is_match = np.any(matches)

        # print(f"{matches=}, {is_match=}")

        if is_match:
            measured_prominence = measured_prominences[matches].max()

            score += ref_prominence * (1 - abs(measured_prominence - ref_prominence))
        else:
            score -= ref_prominence * penalty

    return score


conn = sqlite3.connect("Raman_database.db")

# Add a custom SQL function to aid filtering by elements
conn.create_function("CONTAINS_ONLY_ALLOWED", 2, contains_only_allowed)

cursor = conn.cursor()

# Fetch the length of the database table
cursor.execute("SELECT COUNT(*) FROM database_table")
db_length = cursor.fetchone()[0]
print(f"Database table length: {db_length}")

# Query all filenames at once to reduce database calls
# cursor.execute(f"SELECT filename, peak_xs, peak_prominences, mineral_name, elements, rruff_id FROM database_table")

# database = cursor.fetchall()
# data_dict = {row[0]: row[1:3] for row in database}
# db_filenames = np.array(list(data_dict.keys()))

# database_df = pd.DataFrame(database, columns=["Filename", "Peak_xs", "Peak_prominences", "Mineral", "Elements", "ID"])


def match_spectra(measured_peaks, measured_prominences, measured_range):

    scores = np.zeros(db_length)  # Preallocate for speed

    for i, filename in enumerate(db_filenames):

        peak_xs_str, peak_prominences_str = data_dict[filename]

        peak_xs = np.array(ast.literal_eval(peak_xs_str), dtype=float)
        peak_prominences = np.array(ast.literal_eval(peak_prominences_str), dtype=float)

        scores[i] = calculate_score(
            peak_xs,
            peak_prominences,
            measured_peaks,
            measured_prominences,
            x_tolerance=wavenumber_tolerance,
            prominence_threshold=prominence_threshold,
            measured_range=measured_range,
        )

    # Sort dataframe by max score grouped by mineral
    results_df = database_df.copy()

    results_df["Score"] = scores
    results_df.drop(columns=["Filename", "Peak_xs", "Peak_prominences"], inplace=True)

    results_df = results_df.groupby("Mineral").max()
    results_df = results_df.sort_values("Score", ascending=False)

    best_matches = tuple(results_df.head(n_return).index)

    # display(results_df.head(n_return))

    # best_match = filenames[np.argmax(scores)]

    return best_matches


# RUN MATCHING


cursor.execute("SELECT DISTINCT mineral_name FROM database_table ORDER BY mineral_name")
db_minerals = [min[0] for min in cursor.fetchall()]

test_folder = "fair_unoriented"
file_paths = glob(f"{test_folder}/*")  # [0:5]

validated_paths = []
match_ranks = []
match_scores = []
first_matches = []
mineral_names = []
first_scores = []
peak_counts = []

for filepath in tqdm(file_paths):
    mineral_name = filepath.split("__")[0].split("\\")[1]

    if mineral_name not in db_minerals:
        continue  # ignore minerals that can have no match

    # Read in spectrum
    df = pd.read_csv(filepath, comment="#", names=["wavenumber", "intensity"])

    xx = np.array(df["wavenumber"])
    yy = np.array(df["intensity"] / df["intensity"].max())

    # print(mineral_name)

    peak_xs, peak_ys, peak_prominences = find_peak_positions(
        xx, yy, prominence_threshold=prominence_threshold, remove_bg=True
    )

    # Skip minerals when no peak detected
    n_peaks = len(peak_xs)
    if n_peaks == 0:
        continue

    measured_peaks = peak_xs
    measured_prominences = peak_prominences
    measured_range = (min(xx), max(xx))

    # Extract elements
    if consider_elements:
        elements = ""
        with open(filepath) as file:
            for _ in range(50):  # Parse up to first 50 lines
                line = file.readline()
                if line.startswith("##IDEAL CHEMISTRY="):
                    formula = line.split("=")[1]
                    elements = extract_elements(formula)
                    break
        # Read in database
        cursor.execute(
            f"SELECT filename, peak_xs, peak_prominences, mineral_name, elements, rruff_id FROM database_table WHERE CONTAINS_ONLY_ALLOWED (elements, '{elements}')"
        )
    else:
        cursor.execute(
            f"SELECT filename, peak_xs, peak_prominences, mineral_name, elements, rruff_id FROM database_table"
        )

    database = cursor.fetchall()
    data_dict = {row[0]: row[1:3] for row in database}
    db_filenames = np.array(list(data_dict.keys()))

    database_df = pd.DataFrame(
        database,
        columns=[
            "Filename",
            "Peak_xs",
            "Peak_prominences",
            "Mineral",
            "Elements",
            "ID",
        ],
    )

    # best_matches = match_spectra(measured_peaks, measured_prominences, measured_range)
    scores = np.zeros(len(db_filenames))  # Preallocate for speed

    for i, filename in enumerate(db_filenames):

        peak_xs_str, peak_prominences_str = data_dict[filename]

        peak_xs = np.array(ast.literal_eval(peak_xs_str), dtype=float)
        peak_prominences = np.array(ast.literal_eval(peak_prominences_str), dtype=float)

        scores[i] = calculate_score(
            peak_xs,
            peak_prominences,
            measured_peaks,
            measured_prominences,
            x_tolerance=wavenumber_tolerance,
            prominence_threshold=prominence_threshold,
            measured_range=measured_range,
        )

    # Sort dataframe by max score grouped by mineral
    results_df = database_df.copy()

    results_df["Score"] = scores
    results_df.drop(columns=["Filename", "Peak_xs", "Peak_prominences"], inplace=True)

    results_df = results_df.groupby("Mineral").max()
    results_df = results_df.sort_values("Score", ascending=False)

    best_matches = tuple(results_df.head(n_return).index)
    best_scores = tuple(results_df.head(n_return)["Score"])

    # display(results_df.head(n_return))

    match_rank = 0
    match_score = np.nan
    for i, mineral in enumerate(best_matches):
        if mineral == mineral_name:
            match_rank = i + 1
            match_score = best_scores[i]
            break
        # If no minerals match, rank remains zero

    # print(f"Best match: {best_matches[0]}. Match rank {match_rank}")

    validated_paths.append(filepath)
    mineral_names.append(mineral_name)
    first_matches.append(best_matches[0])
    first_scores.append(best_scores[0])
    match_ranks.append(match_rank)
    match_scores.append(match_score)
    peak_counts.append(n_peaks)

# %%
val_results_df = pd.DataFrame(
    {
        "file_path": validated_paths,
        "mineral_name": mineral_names,
        "first_match": first_matches,
        "first_score": first_scores,
        "match_rank": match_ranks,
        "match_score": match_scores,
        "peak_count": peak_counts,
    }
)
val_results_df

if consider_elements:
    el_str = "elements"
else:
    el_str = "noelements"

# %%
val_results_df.to_csv(
    f"./Validation/Validation_Results_{prominence_threshold}_{wavenumber_tolerance}_{el_str}.csv"
)

# %%
val_df = pd.read_csv(
    f"./Validation/Validation_Results_{prominence_threshold}_{wavenumber_tolerance}_{el_str}.csv"
)
pie_labels = [
    "No match",
    "1st choice",
    "2nd choice",
    "3rd choice",
    "4th choice",
    "5th choice",
    "6th choice",
    "7th choice",
    "8th choice",
    "9th choice",
    "10th choice",
]

# Count occurrences of each match rank
rank_occurences = []
for rank in range(11):
    rank_occurences.append((val_df["match_rank"] == rank).sum())

pie_chart = go.Figure()
pie_chart.add_pie(
    labels=pie_labels,
    values=rank_occurences,
    marker_colors=["#888888"] + colors.sample_colorscale("sunsetdark_r", 10),
    marker_line=dict(color="white", width=2),
    sort=False,
    textinfo="label+percent",
    showlegend=False,
    pull=[0.1] + [0] * 10,
)

pie_chart.update_layout(width=800, height=700)

pie_chart.show()
# %%
pie_chart.write_image(
    f"./Validation/match_success_{prominence_threshold}_{wavenumber_tolerance}_{el_str}.pdf",
    engine="orca",
)
# %%
score_plot = go.Figure()

score_plot.add_scatter(
    x=val_df["match_rank"] - 0.25,
    y=val_df["first_score"],
    marker_opacity=0.1,
    marker_color=colors.qualitative.D3[0],
    mode="markers",
    name="First place score",
    showlegend=False,
)
score_plot.add_scatter(
    x=val_df["match_rank"] + 0.25,
    y=val_df["match_score"],
    marker_opacity=0.1,
    marker_color=colors.qualitative.D3[1],
    mode="markers",
    name="Score of matching mineral",
    showlegend=False,
)

score_plot.add_violin(
    x=val_df["match_rank"],
    y=val_df["first_score"],
    side="negative",
    points=False,
    marker_color=colors.qualitative.D3[0],
    name="First place score",
)
score_plot.add_violin(
    x=val_df["match_rank"],
    y=val_df["match_score"],
    side="positive",
    points=False,
    marker_color=colors.qualitative.D3[1],
    name="Score of matching mineral",
)

score_plot.update_layout(
    width=1000,
    height=700,
    xaxis_title="Matched rank",
    xaxis_dtick=1,
    xaxis_zeroline=False,
    yaxis_title="Score",
    legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="center", x=0.5),
)
# %%
score_plot.write_image(
    f"./Validation/scores_{prominence_threshold}_{wavenumber_tolerance}_{el_str}.pdf", engine="orca"
)
# %%
peak_plot = go.Figure()

peak_plot.add_scatter(
    x=val_df["peak_count"], y=val_df["first_score"], marker_opacity=0.2, mode="markers"
)

# %%
