#!/usr/bin/env python3
"""
Local Monte Carlo mediation and total-effect analysis for ABCD and UKB datasets.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
import statsmodels.api as sm

MEDIATION_RESULT_COLUMNS = [
    "X",
    "Mediator",
    "Y",
    "a",
    "b",
    "direct",
    "indirect",
    "a_ci_low",
    "a_ci_high",
    "a_p",
    "b_ci_low",
    "b_ci_high",
    "b_p",
    "direct_ci_low",
    "direct_ci_high",
    "direct_p",
    "indirect_ci_low",
    "indirect_ci_high",
    "indirect_p",
    "N",
    "N_CASES",
    "N_CONTROLS",
    "error",
]

TOTAL_BASE_RESULT_COLUMNS = [
    "X",
    "Y",
    "total",
    "total_ci_low",
    "total_ci_high",
    "total_p",
    "OR",
    "OR_ci_low",
    "OR_ci_high",
    "N",
    "N_CASES",
    "N_CONTROL",
    "error",
]


def attenuation(base: float, adjusted: float) -> float:
    """Compute percentage attenuation of adjusted relative to base.

    Both arguments should be fitted model coefficients (beta, log-odds scale),
    not Monte Carlo means, so attenuation carries no simulation noise.
    """
    if not np.isfinite(base) or abs(base) < 1e-8:
        return np.nan
    return float(100.0 * (base - adjusted) / base)


def get_total_result_columns(extra_covariates: Sequence[str] | None) -> list[str]:
    """Return output column names for total-effect analysis."""
    if not extra_covariates:
        return list(TOTAL_BASE_RESULT_COLUMNS)

    cols = ["X", "Y", "total", "total_p"]
    for extra in extra_covariates:
        cols.extend(
            [
                f"total_after_{extra}",
                f"total_after_{extra}_p",
                f"attenuation_after_{extra}",
            ]
        )
    cols.extend(
        [
            "total_after_all_extras",
            "total_after_all_extras_p",
            "attenuation_after_all_extras",
            "N",
            "N_CASES",
            "N_CONTROL",
            "error",
        ]
    )
    return cols


def parse_arguments() -> argparse.Namespace:
    """Parse command-line arguments without defaults (except optional flags)."""
    parser = argparse.ArgumentParser(
        description=(
            "Run local Monte Carlo mediation or total-effect analyses "
            "for ABCD or UKB."
        )
    )

    parser.add_argument(
        "--analysis",
        type=str,
        choices=["mediation", "total"],
        required=True,
        help="Analysis type: 'mediation' or 'total'.",
    )
    parser.add_argument(
        "--dataset",
        type=str,
        choices=["abcd", "ukb"],
        required=True,
        help="Dataset type: 'abcd' (ksads diagnosis cols) or 'ukb' (F##/G## cols).",
    )
    parser.add_argument(
        "--control-group",
        type=str,
        choices=["no_disease", "not_y"],
        default="no_disease",
        help=(
            "Control group definition: 'no_disease' (no diagnoses across all "
            "dataset-specific columns) or 'not_y' (rows where Y == 0)."
        ),
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        required=True,
        help="Directory containing the input CSV files.",
    )
    parser.add_argument(
        "--info-file",
        type=str,
        required=True,
        help="CSV filename containing X, Y (and Mediator for mediation).",
    )
    parser.add_argument(
        "--data-file",
        type=str,
        required=True,
        help="CSV filename containing the analysis dataset.",
    )
    parser.add_argument(
        "--output-file",
        type=Path,
        required=True,
        help="Path to write the output CSV file.",
    )
    parser.add_argument(
        "--cluster-col",
        type=str,
        default=None,
        help="Optional family ID column for cluster-robust SEs; omit for standard SEs.",
    )
    parser.add_argument(
        "--covariates",
        nargs="+",
        type=str,
        required=True,
        help="Base covariate column names (always included).",
    )
    parser.add_argument(
        "--extra-covariates",
        nargs="+",
        type=str,
        default=None,
        help=(
            "Optional extra covariate(s) for total-effect attenuation analysis "
            "(accepts one or more column names)."
        ),
    )
    parser.add_argument(
        "--n-draws",
        type=int,
        required=True,
        help="Number of Monte Carlo draws per model.",
    )
    parser.add_argument(
        "--min-cases",
        type=int,
        required=True,
        help="Minimum required number of cases (n_cases must be > min_cases).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        required=True,
        help="Base random seed for reproducible Monte Carlo sampling.",
    )

    return parser.parse_args()


def load_data(
    data_dir: Path,
    info_filename: str,
    data_filename: str,
    analysis: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load the specification and main analysis datasets."""
    info_path = data_dir / info_filename
    data_path = data_dir / data_filename

    if not info_path.is_file():
        raise FileNotFoundError(f"Info file not found: {info_path}")

    if not data_path.is_file():
        raise FileNotFoundError(f"Main data file not found: {data_path}")

    info = pd.read_csv(info_path)
    df_main = pd.read_csv(data_path)
    validate_info_dataframe(info=info, analysis=analysis)

    return info, df_main


def validate_info_dataframe(info: pd.DataFrame, analysis: str) -> None:
    """Validate required columns in the info file based on --analysis."""
    if analysis == "mediation":
        required_columns = {"X", "Mediator", "Y"}
    elif analysis == "total":
        required_columns = {"X", "Y"}
    else:
        raise ValueError(f"Unsupported analysis mode: {analysis}")

    missing_columns = required_columns.difference(info.columns)
    if missing_columns:
        raise ValueError(
            "Info file missing required columns for "
            f"analysis='{analysis}': {sorted(missing_columns)}"
        )


def validate_model_columns(
    data: pd.DataFrame,
    required_vars: Sequence[str],
    covariates: Sequence[str],
    cluster_col: str | None,
) -> None:
    """Validate that all required columns exist in the main dataset."""
    required_columns = {*required_vars, *covariates}
    if cluster_col is not None:
        required_columns.add(cluster_col)

    missing_columns = required_columns.difference(data.columns)
    if missing_columns:
        raise KeyError(
            f"Required analysis columns are missing: {sorted(missing_columns)}"
        )


def identify_diagnosis_columns(data: pd.DataFrame, dataset: str) -> list[str]:
    """Identify diagnosis indicator columns based on dataset ('abcd' or 'ukb')."""
    if dataset == "abcd":
        return [
            column
            for column in data.columns
            if "ksads" in str(column).lower()
        ]

    if dataset == "ukb":
        return [
            column
            for column in data.columns
            if re.fullmatch(r"[FG]\d{2}", str(column))
        ]

    raise ValueError(f"Unsupported dataset: {dataset}")


def create_control_pool(data: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """Create the control pool where all dataset-specific diagnosis columns equal 0."""
    diagnosis_columns = identify_diagnosis_columns(data=data, dataset=dataset)
    if not diagnosis_columns:
        raise ValueError(
            f"No diagnosis indicator columns found for dataset '{dataset}'."
        )

    control_mask = data[diagnosis_columns].eq(0).all(axis=1)
    return data.loc[control_mask].copy()


def fit_glm_binomial(
    data: pd.DataFrame,
    outcome_col: str,
    predictor_cols: Sequence[str],
    cluster_col: str | None,
):
    """Fit a Binomial GLM with optional family-clustered standard errors."""
    predictors = sm.add_constant(
        data[list(predictor_cols)],
        has_constant="add",
    )
    glm_model = sm.GLM(
        data[outcome_col],
        predictors,
        family=sm.families.Binomial(),
    )

    if cluster_col is not None:
        return glm_model.fit(
            cov_type="cluster",
            cov_kwds={"groups": data[cluster_col]},
        )
    return glm_model.fit()


def fit_mediation_models(
    data: pd.DataFrame,
    x: str,
    mediator: str,
    y: str,
    covariates: Sequence[str],
    cluster_col: str | None,
) -> tuple[float, float, float, float, np.ndarray]:
    """Fit OLS mediator and Binomial GLM outcome models once."""
    mediator_predictors = sm.add_constant(
        data[[x, *covariates]],
        has_constant="add",
    )
    mediator_ols = sm.OLS(data[mediator], mediator_predictors)

    if cluster_col is not None:
        mediator_model = mediator_ols.fit(
            cov_type="cluster",
            cov_kwds={"groups": data[cluster_col]},
        )
    else:
        mediator_model = mediator_ols.fit()

    a_hat = float(mediator_model.params[x])
    a_var = float(mediator_model.cov_params().loc[x, x])
    if not np.isfinite(a_var) or a_var < 0:
        raise ValueError("Invalid variance for path a.")
    a_se = float(np.sqrt(a_var))

    outcome_model = fit_glm_binomial(
        data=data,
        outcome_col=y,
        predictor_cols=[x, mediator, *covariates],
        cluster_col=cluster_col,
    )

    b_hat = float(outcome_model.params[mediator])
    direct_hat = float(outcome_model.params[x])
    outcome_cov_bd = (
        outcome_model.cov_params()
        .loc[[mediator, x], [mediator, x]]
        .to_numpy(dtype=float)
    )

    if not np.all(np.isfinite(outcome_cov_bd)):
        raise ValueError("Non-finite values in outcome parameter covariance.")

    return a_hat, a_se, b_hat, direct_hat, outcome_cov_bd


def fit_total_model(
    data: pd.DataFrame,
    x: str,
    y: str,
    covariates: Sequence[str],
    cluster_col: str | None,
) -> tuple[float, float]:
    """Fit Binomial GLM for Y ~ 1 + X + covariates and return (total_hat, total_se)."""
    outcome_model = fit_glm_binomial(
        data=data,
        outcome_col=y,
        predictor_cols=[x, *covariates],
        cluster_col=cluster_col,
    )

    total_hat = float(outcome_model.params[x])
    total_var = float(outcome_model.cov_params().loc[x, x])
    if not np.isfinite(total_var) or total_var < 0:
        raise ValueError("Invalid variance for total effect path X -> Y.")

    total_se = float(np.sqrt(total_var))
    return total_hat, total_se


def draw_mediation_distributions(
    a_hat: float,
    a_se: float,
    b_hat: float,
    direct_hat: float,
    outcome_cov_bd: np.ndarray,
    n_draws: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Simulate Monte Carlo distributions for a, b, direct, and indirect."""
    a_draws = rng.normal(loc=a_hat, scale=a_se, size=n_draws)

    bd_draws = rng.multivariate_normal(
        mean=[b_hat, direct_hat],
        cov=outcome_cov_bd,
        size=n_draws,
    )
    b_draws = bd_draws[:, 0]
    direct_draws = bd_draws[:, 1]
    indirect_draws = a_draws * b_draws

    return a_draws, b_draws, direct_draws, indirect_draws


def draw_total_distribution(
    total_hat: float,
    total_se: float,
    n_draws: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Simulate Monte Carlo draws for the log-odds total effect."""
    return rng.normal(loc=total_hat, scale=total_se, size=n_draws)


def calculate_percentile_ci(
    distribution: Sequence[float],
    alpha: float,
) -> tuple[float, float]:
    """Calculate a percentile-based confidence interval."""
    values = np.asarray(distribution, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.nan, np.nan

    lower, upper = np.percentile(
        values,
        [100 * alpha / 2, 100 * (1 - alpha / 2)],
    )
    return float(lower), float(upper)


def calculate_mc_pvalue(distribution: Sequence[float]) -> float:
    """Calculate a two-sided sign-based Monte Carlo p-value.

    Uses the (k + 1) / (n + 1) correction so the p-value is never exactly 0;
    the smallest attainable value is 2 / (n_draws + 1). Capped at 1.
    """
    values = np.asarray(distribution, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.nan

    n_positive = int(np.sum(values > 0))
    n_negative = int(np.sum(values < 0))
    n_nonzero = n_positive + n_negative
    if n_nonzero == 0:
        return np.nan

    k_min = min(n_positive, n_negative)
    return float(min(1.0, 2 * (k_min + 1) / (n_nonzero + 1)))


def summarize_distribution(
    distribution: Sequence[float],
    alpha: float,
) -> tuple[float, float, float, float]:
    """Return mean, lower CI, upper CI, and two-sided MC p-value."""
    values = np.asarray(distribution, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.nan, np.nan, np.nan, np.nan

    ci_low, ci_high = calculate_percentile_ci(values, alpha=alpha)
    p_value = calculate_mc_pvalue(values)
    return float(np.mean(values)), ci_low, ci_high, p_value


def create_mediation_error_result(
    x: str,
    mediator: str,
    y: str,
    n: float,
    n_cases: float,
    n_controls: float,
    error: str,
) -> pd.DataFrame:
    """Create a one-row mediation result DataFrame for a failed analysis."""
    result = {
        "X": x,
        "Mediator": mediator,
        "Y": y,
        "a": np.nan,
        "b": np.nan,
        "direct": np.nan,
        "indirect": np.nan,
        "a_ci_low": np.nan,
        "a_ci_high": np.nan,
        "a_p": np.nan,
        "b_ci_low": np.nan,
        "b_ci_high": np.nan,
        "b_p": np.nan,
        "direct_ci_low": np.nan,
        "direct_ci_high": np.nan,
        "direct_p": np.nan,
        "indirect_ci_low": np.nan,
        "indirect_ci_high": np.nan,
        "indirect_p": np.nan,
        "N": n,
        "N_CASES": n_cases,
        "N_CONTROLS": n_controls,
        "error": error,
    }
    return pd.DataFrame([result], columns=MEDIATION_RESULT_COLUMNS)


def create_mediation_success_result(
    x: str,
    mediator: str,
    y: str,
    a_distribution: Sequence[float],
    b_distribution: Sequence[float],
    direct_distribution: Sequence[float],
    indirect_distribution: Sequence[float],
    n: int,
    n_cases: int,
    n_controls: int,
    alpha: float,
) -> pd.DataFrame:
    """Summarize Monte Carlo mediation distributions in a one-row DataFrame."""
    a_mean, a_low, a_high, a_p = summarize_distribution(a_distribution, alpha)
    b_mean, b_low, b_high, b_p = summarize_distribution(b_distribution, alpha)
    direct_mean, direct_low, direct_high, direct_p = summarize_distribution(
        direct_distribution, alpha
    )
    indirect_mean, indirect_low, indirect_high, indirect_p = (
        summarize_distribution(indirect_distribution, alpha)
    )

    result = {
        "X": x,
        "Mediator": mediator,
        "Y": y,
        "a": a_mean,
        "b": b_mean,
        "direct": direct_mean,
        "indirect": indirect_mean,
        "a_ci_low": a_low,
        "a_ci_high": a_high,
        "a_p": a_p,
        "b_ci_low": b_low,
        "b_ci_high": b_high,
        "b_p": b_p,
        "direct_ci_low": direct_low,
        "direct_ci_high": direct_high,
        "direct_p": direct_p,
        "indirect_ci_low": indirect_low,
        "indirect_ci_high": indirect_high,
        "indirect_p": indirect_p,
        "N": n,
        "N_CASES": n_cases,
        "N_CONTROLS": n_controls,
        "error": np.nan,
    }
    return pd.DataFrame([result], columns=MEDIATION_RESULT_COLUMNS)


def create_total_error_result(
    x: str,
    y: str,
    n: float,
    n_cases: float,
    n_control: float,
    error: str,
    extra_covariates: Sequence[str] | None,
) -> pd.DataFrame:
    """Create a one-row total-effect result DataFrame for a failed analysis."""
    columns = get_total_result_columns(extra_covariates)
    result = {col: np.nan for col in columns}
    result["X"] = x
    result["Y"] = y
    result["N"] = n
    result["N_CASES"] = n_cases
    result["N_CONTROL"] = n_control
    result["error"] = error
    return pd.DataFrame([result], columns=columns)


def create_total_success_result(
    x: str,
    y: str,
    total_distribution: Sequence[float],
    n: int,
    n_cases: int,
    n_control: int,
    alpha: float,
    extra_summaries: dict[str, tuple[float, float, float]] | None,
    extra_covariates: Sequence[str] | None,
    base_beta: float = np.nan,
    error_message: str | float = np.nan,
) -> pd.DataFrame:
    """Summarize Monte Carlo total-effect (and optional attenuation) results.

    extra_summaries maps each extra covariate (and "__ALL__") to
    (mc_mean, mc_p, beta). Attenuation uses base_beta and the adjusted beta.
    """
    values = np.asarray(total_distribution, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return create_total_error_result(
            x=x,
            y=y,
            n=n,
            n_cases=n_cases,
            n_control=n_control,
            error="empty_or_nonfinite_mc_draws",
            extra_covariates=extra_covariates,
        )

    total_mean = float(np.mean(values))
    total_p = calculate_mc_pvalue(values)
    columns = get_total_result_columns(extra_covariates)

    result: dict[str, object] = {
        "X": x,
        "Y": y,
        "total": total_mean,
        "total_p": total_p,
        "N": n,
        "N_CASES": n_cases,
        "N_CONTROL": n_control,
        "error": error_message,
    }

    if not extra_covariates:
        total_ci_low, total_ci_high = calculate_percentile_ci(values, alpha=alpha)
        result["total_ci_low"] = total_ci_low
        result["total_ci_high"] = total_ci_high
        result["OR"] = float(np.exp(total_mean))
        result["OR_ci_low"] = (
            float(np.exp(total_ci_low)) if np.isfinite(total_ci_low) else np.nan
        )
        result["OR_ci_high"] = (
            float(np.exp(total_ci_high)) if np.isfinite(total_ci_high) else np.nan
        )
    else:
        summaries = extra_summaries or {}
        for extra in extra_covariates:
            adj_mean, adj_p, adj_beta = summaries.get(extra, (np.nan, np.nan, np.nan))
            result[f"total_after_{extra}"] = adj_mean
            result[f"total_after_{extra}_p"] = adj_p
            result[f"attenuation_after_{extra}"] = attenuation(base_beta, adj_beta)

        all_mean, all_p, all_beta = summaries.get(
            "__ALL__", (np.nan, np.nan, np.nan)
        )
        result["total_after_all_extras"] = all_mean
        result["total_after_all_extras_p"] = all_p
        result["attenuation_after_all_extras"] = attenuation(base_beta, all_beta)

    return pd.DataFrame([result], columns=columns)


def prepare_analysis_sample(
    df_main: pd.DataFrame,
    controls_pool: pd.DataFrame | None,
    control_group: str,
    x: str,
    y: str,
    model_vars: Sequence[str],
    covariates: Sequence[str],
    cluster_col: str | None,
    min_cases: int,
) -> tuple[pd.DataFrame | None, int, int, int, str | None]:
    """Build complete case + control analysis DataFrame or return an error code.

    N, N_CASES and N_CONTROLS are counted on the final complete-case sample
    (after dropping rows with missing model variables, covariates or cluster
    IDs), and the --min-cases threshold is applied to that same sample.
    """
    cases = df_main.loc[df_main[y].eq(1) & df_main[x].notna()].copy()

    if control_group == "no_disease":
        if controls_pool is None:
            raise ValueError("controls_pool is required for control_group='no_disease'.")
        controls = controls_pool
    elif control_group == "not_y":
        controls = df_main.loc[df_main[y].eq(0)].copy()
    else:
        raise ValueError(f"Unsupported control_group: {control_group}")

    required_columns = list(dict.fromkeys([*model_vars, *covariates]))
    if cluster_col is not None and cluster_col not in required_columns:
        required_columns.append(cluster_col)

    analysis_data = pd.concat(
        [cases, controls],
        ignore_index=True,
    )[required_columns].dropna()

    n_cases = int(analysis_data[y].eq(1).sum())
    n_controls = int(analysis_data[y].eq(0).sum())
    total_n = int(len(analysis_data))

    if n_cases <= min_cases:
        return None, total_n, n_cases, n_controls, f"too_few_cases: required > {min_cases}"

    if analysis_data.empty or analysis_data[y].nunique() < 2:
        return (
            None,
            total_n,
            n_cases,
            n_controls,
            "insufficient_complete_data_or_outcome_variation",
        )

    return analysis_data, total_n, n_cases, n_controls, None


def run_single_mediation(
    df_main: pd.DataFrame,
    controls_pool: pd.DataFrame | None,
    control_group: str,
    x: str,
    mediator: str,
    y: str,
    covariates: Sequence[str],
    cluster_col: str | None,
    n_draws: int,
    min_cases: int,
    random_seed: int,
    alpha: float,
) -> pd.DataFrame:
    """Run Monte Carlo mediation analysis for one (X, Mediator, Y) triplet."""
    n_cases = 0
    n_controls = len(controls_pool) if controls_pool is not None else 0
    total_n = n_controls

    try:
        validate_model_columns(
            data=df_main,
            required_vars=[x, mediator, y],
            covariates=covariates,
            cluster_col=cluster_col,
        )

        analysis_data, total_n, n_cases, n_controls, err = prepare_analysis_sample(
            df_main=df_main,
            controls_pool=controls_pool,
            control_group=control_group,
            x=x,
            y=y,
            model_vars=[x, mediator, y],
            covariates=covariates,
            cluster_col=cluster_col,
            min_cases=min_cases,
        )
        if err is not None or analysis_data is None:
            return create_mediation_error_result(
                x=x,
                mediator=mediator,
                y=y,
                n=total_n,
                n_cases=n_cases,
                n_controls=n_controls,
                error=err or "unknown_sample_error",
            )

        a_hat, a_se, b_hat, direct_hat, outcome_cov_bd = fit_mediation_models(
            data=analysis_data,
            x=x,
            mediator=mediator,
            y=y,
            covariates=covariates,
            cluster_col=cluster_col,
        )

        rng = np.random.default_rng(random_seed)
        a_dist, b_dist, direct_dist, indirect_dist = draw_mediation_distributions(
            a_hat=a_hat,
            a_se=a_se,
            b_hat=b_hat,
            direct_hat=direct_hat,
            outcome_cov_bd=outcome_cov_bd,
            n_draws=n_draws,
            rng=rng,
        )

        return create_mediation_success_result(
            x=x,
            mediator=mediator,
            y=y,
            a_distribution=a_dist,
            b_distribution=b_dist,
            direct_distribution=direct_dist,
            indirect_distribution=indirect_dist,
            n=total_n,
            n_cases=n_cases,
            n_controls=n_controls,
            alpha=alpha,
        )

    except Exception as error:
        return create_mediation_error_result(
            x=x,
            mediator=mediator,
            y=y,
            n=total_n,
            n_cases=n_cases,
            n_controls=n_controls,
            error=f"{type(error).__name__}: {error}",
        )


def run_single_total(
    df_main: pd.DataFrame,
    controls_pool: pd.DataFrame | None,
    control_group: str,
    x: str,
    y: str,
    covariates: Sequence[str],
    extra_covariates: Sequence[str] | None,
    cluster_col: str | None,
    n_draws: int,
    min_cases: int,
    random_seed: int,
    alpha: float,
) -> pd.DataFrame:
    """Run Monte Carlo total-effect analysis (and optional attenuation) for (X, Y)."""
    n_cases = 0
    n_controls = len(controls_pool) if controls_pool is not None else 0
    total_n = n_controls
    all_covs = list(dict.fromkeys([*covariates, *(extra_covariates or [])]))

    try:
        validate_model_columns(
            data=df_main,
            required_vars=[x, y],
            covariates=all_covs,
            cluster_col=cluster_col,
        )

        # When extra covariates are provided, all_covs enforces the exact same
        # complete-case rows across base, each single extra, and all extras.
        analysis_data, total_n, n_cases, n_controls, err = prepare_analysis_sample(
            df_main=df_main,
            controls_pool=controls_pool,
            control_group=control_group,
            x=x,
            y=y,
            model_vars=[x, y],
            covariates=all_covs,
            cluster_col=cluster_col,
            min_cases=min_cases,
        )
        if err is not None or analysis_data is None:
            return create_total_error_result(
                x=x,
                y=y,
                n=total_n,
                n_cases=n_cases,
                n_control=n_controls,
                error=err or "unknown_sample_error",
                extra_covariates=extra_covariates,
            )

        base_hat, base_se = fit_total_model(
            data=analysis_data,
            x=x,
            y=y,
            covariates=covariates,
            cluster_col=cluster_col,
        )

        rng = np.random.default_rng(random_seed)
        total_draws = draw_total_distribution(
            total_hat=base_hat,
            total_se=base_se,
            n_draws=n_draws,
            rng=rng,
        )

        extra_summaries: dict[str, tuple[float, float, float]] = {}
        extra_errors: list[str] = []
        if extra_covariates:
            for idx, extra in enumerate(extra_covariates):
                try:
                    adj_covs = list(dict.fromkeys([*covariates, extra]))
                    adj_hat, adj_se = fit_total_model(
                        data=analysis_data,
                        x=x,
                        y=y,
                        covariates=adj_covs,
                        cluster_col=cluster_col,
                    )
                    adj_rng = np.random.default_rng(random_seed + 10_000 + idx)
                    adj_draws = draw_total_distribution(
                        total_hat=adj_hat,
                        total_se=adj_se,
                        n_draws=n_draws,
                        rng=adj_rng,
                    )
                    extra_summaries[extra] = (
                        float(np.mean(adj_draws)),
                        calculate_mc_pvalue(adj_draws),
                        adj_hat,
                    )
                except Exception as exc:
                    msg = f"{extra}: {type(exc).__name__}: {exc}"
                    print(f"  [WARN] X={x} Y={y} extra={msg}")
                    extra_errors.append(msg)
                    extra_summaries[extra] = (np.nan, np.nan, np.nan)

            try:
                all_hat, all_se = fit_total_model(
                    data=analysis_data,
                    x=x,
                    y=y,
                    covariates=all_covs,
                    cluster_col=cluster_col,
                )
                all_rng = np.random.default_rng(random_seed + 99_999)
                all_draws = draw_total_distribution(
                    total_hat=all_hat,
                    total_se=all_se,
                    n_draws=n_draws,
                    rng=all_rng,
                )
                extra_summaries["__ALL__"] = (
                    float(np.mean(all_draws)),
                    calculate_mc_pvalue(all_draws),
                    all_hat,
                )
            except Exception as exc:
                msg = f"all_extras: {type(exc).__name__}: {exc}"
                print(f"  [WARN] X={x} Y={y} extra={msg}")
                extra_errors.append(msg)
                extra_summaries["__ALL__"] = (np.nan, np.nan, np.nan)

        error_message: str | float = "; ".join(extra_errors) if extra_errors else np.nan

        return create_total_success_result(
            x=x,
            y=y,
            total_distribution=total_draws,
            n=total_n,
            n_cases=n_cases,
            n_control=n_controls,
            alpha=alpha,
            extra_summaries=extra_summaries,
            extra_covariates=extra_covariates,
            base_beta=base_hat,
            error_message=error_message,
        )

    except Exception as error:
        return create_total_error_result(
            x=x,
            y=y,
            n=total_n,
            n_cases=n_cases,
            n_control=n_controls,
            error=f"{type(error).__name__}: {error}",
            extra_covariates=extra_covariates,
        )


def run_all_models(
    info: pd.DataFrame,
    df_main: pd.DataFrame,
    controls_pool: pd.DataFrame | None,
    control_group: str,
    analysis: str,
    dataset: str,
    covariates: Sequence[str],
    extra_covariates: Sequence[str] | None,
    cluster_col: str | None,
    n_draws: int,
    min_cases: int,
    seed: int,
    alpha: float,
) -> pd.DataFrame:
    """Run all mediation or total-effect specifications locally."""
    results: list[pd.DataFrame] = []
    total_models = len(info)

    for model_index, (_, row) in enumerate(info.iterrows()):
        x = str(row["X"])
        y = str(row["Y"])
        model_seed = seed + model_index

        if analysis == "mediation":
            mediator = str(row["Mediator"])
            print(
                f"[{model_index + 1}/{total_models}] "
                f"analysis={analysis} dataset={dataset} control_group={control_group} "
                f"X={x} -> Mediator={mediator} -> Y={y}"
            )
            row_result = run_single_mediation(
                df_main=df_main,
                controls_pool=controls_pool,
                control_group=control_group,
                x=x,
                mediator=mediator,
                y=y,
                covariates=covariates,
                cluster_col=cluster_col,
                n_draws=n_draws,
                min_cases=min_cases,
                random_seed=model_seed,
                alpha=alpha,
            )
        elif analysis == "total":
            print(
                f"[{model_index + 1}/{total_models}] "
                f"analysis={analysis} dataset={dataset} control_group={control_group} "
                f"X={x} -> Y={y}"
            )
            row_result = run_single_total(
                df_main=df_main,
                controls_pool=controls_pool,
                control_group=control_group,
                x=x,
                y=y,
                covariates=covariates,
                extra_covariates=extra_covariates,
                cluster_col=cluster_col,
                n_draws=n_draws,
                min_cases=min_cases,
                random_seed=model_seed,
                alpha=alpha,
            )
        else:
            raise ValueError(f"Unsupported analysis mode: {analysis}")

        results.append(row_result)

    target_cols = (
        MEDIATION_RESULT_COLUMNS
        if analysis == "mediation"
        else get_total_result_columns(extra_covariates)
    )
    if not results:
        return pd.DataFrame(columns=target_cols)

    return pd.concat(results, ignore_index=True)


def save_results(results: pd.DataFrame, output_file: Path) -> Path:
    """Save the combined results DataFrame to a CSV file."""
    output_file.parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(output_file, index=False)
    print(f"Saved results to: {output_file}")
    return output_file


def main() -> None:
    """CLI entry point."""
    args = parse_arguments()

    if args.n_draws <= 0:
        raise ValueError("--n-draws must be greater than zero.")
    if args.min_cases < 0:
        raise ValueError("--min-cases must be zero or greater.")
    if args.analysis == "mediation" and args.extra_covariates:
        raise ValueError(
            "--extra-covariates is only supported for --analysis total."
        )

    info, df_main = load_data(
        data_dir=args.data_dir,
        info_filename=args.info_file,
        data_filename=args.data_file,
        analysis=args.analysis,
    )

    missing_covariates = set(args.covariates).difference(df_main.columns)
    if missing_covariates:
        raise ValueError(
            f"Main dataset is missing covariates: {sorted(missing_covariates)}"
        )

    if args.extra_covariates:
        missing_extra = set(args.extra_covariates).difference(df_main.columns)
        if missing_extra:
            raise ValueError(
                f"Main dataset is missing extra covariates: {sorted(missing_extra)}"
            )

    controls_pool = (
        create_control_pool(data=df_main, dataset=args.dataset)
        if args.control_group == "no_disease"
        else None
    )

    results = run_all_models(
        info=info,
        df_main=df_main,
        controls_pool=controls_pool,
        control_group=args.control_group,
        analysis=args.analysis,
        dataset=args.dataset,
        covariates=args.covariates,
        extra_covariates=args.extra_covariates,
        cluster_col=args.cluster_col,
        n_draws=args.n_draws,
        min_cases=args.min_cases,
        seed=args.seed,
        alpha=0.05,
    )

    save_results(results=results, output_file=args.output_file)


if __name__ == "__main__":
    main()