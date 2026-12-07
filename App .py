"""Streamlit interface for qpcr_analysis.py (standard curve + delta-delta Ct).

Run locally: streamlit run app.py
Place this file in the same folder as qpcr_analysis.py.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

from qpcr_analysis import delta_delta_ct, fit_standard_curve, make_experiment, make_standard_curve

DDCT_COLUMNS = {"group", "replicate", "gene", "ct"}
CURVE_COLUMNS = {"log10_quantity", "ct"}

st.set_page_config(page_title="qPCR analysis", page_icon="🧬", layout="centered")
st.title("qPCR analysis")
st.caption(
    "Do not upload confidential or unpublished data: files are processed on a "
    "third-party server. Example data are simulated."
)


def read_csv(file, required: set) -> pd.DataFrame | None:
    """Read a CSV and validate columns and Ct values. Show a clear error and return None if invalid."""
    try:
        df = pd.read_csv(file)
    except Exception as e:
        st.error(f"Could not read the file as CSV: {e}")
        return None
    df.columns = [c.strip().lower() for c in df.columns]
    missing = required - set(df.columns)
    if missing:
        st.error(f"Missing columns: {sorted(missing)}. Found: {list(df.columns)}")
        return None
    df["ct"] = pd.to_numeric(df["ct"], errors="coerce")
    n_bad = int(df["ct"].isna().sum())
    if n_bad:
        st.warning(f"{n_bad} row(s) with empty or non-numeric Ct were removed (e.g. undetermined).")
        df = df.dropna(subset=["ct"])
    if df.empty:
        st.error("No valid rows after cleaning.")
        return None
    return df


tab_ddct, tab_curve = st.tabs(["ΔΔCt", "Standard curve"])

# ---------------------------------------------------------------- ΔΔCt tab
with tab_ddct:
    st.markdown("CSV with columns: `group`, `replicate`, `gene`, `ct` (long format, one row per well/gene).")
    st.download_button(
        "Download example CSV",
        make_experiment().to_csv(index=False),
        "experiment_example.csv",
        "text/csv",
    )
    file = st.file_uploader("Upload your CSV", type="csv", key="ddct")

    if file:
        df = read_csv(file, DDCT_COLUMNS)
        if df is not None:
            df["group"] = df["group"].astype(str)
            df["gene"] = df["gene"].astype(str)
            genes = sorted(df["gene"].unique())
            groups = sorted(df["group"].unique())

            if len(genes) < 2:
                st.error("At least two genes (reference and target) are required.")
            elif len(groups) < 2:
                st.error("At least two groups (control and treated) are required.")
            else:
                ref = st.selectbox("Reference gene", genes)
                target = st.selectbox("Target gene", [g for g in genes if g != ref])
                control = st.selectbox("Control group", groups)

                try:
                    per_rep, summary = delta_delta_ct(df, ref, target, control)
                except Exception as e:
                    st.error(f"Calculation failed: {e}")
                    per_rep = None

                if per_rep is not None:
                    n_incomplete = int(per_rep["dct"].isna().sum())
                    if n_incomplete:
                        st.warning(
                            f"{n_incomplete} replicate(s) lack the reference or target gene "
                            "and are excluded from the summary."
                        )
                    st.subheader("Summary by group")
                    st.dataframe(summary, hide_index=True)

                    fig, ax = plt.subplots(figsize=(5, 4))
                    ax.bar(summary["group"], summary["fold_change_mean"],
                           yerr=summary["fold_change_sd"].fillna(0), capsize=5, color="#0f2a44")
                    ax.axhline(1, color="#c0392b", linestyle="--", linewidth=1)
                    ax.set_ylabel("Fold change (2^-ΔΔCt)")
                    fig.tight_layout()
                    st.pyplot(fig)

                    st.caption(
                        "Mean and SD are computed on fold change values. Because 2^-ΔΔCt is "
                        "skewed, many prefer statistics on ΔCt (log scale). Technical "
                        "replicates with the same group/replicate/gene are averaged."
                    )
                    st.subheader("Per-replicate values")
                    st.dataframe(per_rep, hide_index=True)
                    st.download_button("Download per-replicate results",
                                       per_rep.to_csv(index=False), "per_replicate_ddct.csv", "text/csv")
                    st.download_button("Download summary",
                                       summary.to_csv(index=False), "summary_fold_change.csv", "text/csv")

# ------------------------------------------------------ Standard curve tab
with tab_curve:
    st.markdown("CSV with columns: `log10_quantity`, `ct` (dilution series, replicates allowed).")
    st.download_button(
        "Download example CSV",
        make_standard_curve().to_csv(index=False),
        "standard_curve_example.csv",
        "text/csv",
    )
    file_c = st.file_uploader("Upload your CSV", type="csv", key="curve")

    if file_c:
        df_c = read_csv(file_c, CURVE_COLUMNS)
        if df_c is not None:
            df_c["log10_quantity"] = pd.to_numeric(df_c["log10_quantity"], errors="coerce")
            df_c = df_c.dropna(subset=["log10_quantity"])
            if df_c["log10_quantity"].nunique() < 3:
                st.error("At least 3 different dilution points are required.")
            else:
                slope, intercept, r2, eff = fit_standard_curve(df_c)
                c1, c2, c3 = st.columns(3)
                c1.metric("Slope", f"{slope:.3f}")
                c2.metric("Efficiency", f"{eff:.1f}%")
                c3.metric("R²", f"{r2:.4f}")
                if not 90 <= eff <= 110:
                    st.warning("Efficiency outside the usual 90–110% range.")

                fig, ax = plt.subplots(figsize=(5.5, 4))
                ax.scatter(df_c["log10_quantity"], df_c["ct"], color="#0f2a44")
                xs = np.linspace(df_c["log10_quantity"].min(), df_c["log10_quantity"].max(), 50)
                ax.plot(xs, slope * xs + intercept, color="#c0392b")
                ax.set_xlabel("log10 quantity")
                ax.set_ylabel("Ct")
                fig.tight_layout()
                st.pyplot(fig)
