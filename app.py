import pandas as pd
import streamlit as st
from abtestkit import analyze_test, days_needed, posterior_curves, sample_size, srm_check

st.set_page_config(page_title="abtestkit", page_icon="🧪", layout="centered")
st.title("🧪 abtestkit")
st.write("Analyse an A/B test, plan its sample size, or check your traffic split.")

tab_test, tab_size, tab_srm = st.tabs(["Analyse a test", "Sample size", "Traffic split (SRM)"])

with tab_test:
    c1, c2 = st.columns(2)
    n_a = c1.number_input("A visitors", 1, value=1000, step=100)
    k_a = c1.number_input("A conversions", 0, value=100, step=10)
    n_b = c2.number_input("B visitors", 1, value=1000, step=100)
    k_b = c2.number_input("B conversions", 0, value=120, step=10)
    alpha = st.select_slider("Significance level (alpha)", [0.01, 0.05, 0.10], value=0.05)
    if k_a > n_a or k_b > n_b:
        st.error("Conversions cannot exceed visitors.")
    else:
        r = analyze_test(int(k_a), int(n_a), int(k_b), int(n_b), alpha=alpha, samples=50_000)
        m1, m2, m3 = st.columns(3)
        m1.metric("Lift (B vs A)", f"{r['diff'] * 100:+.2f} pp",
                  None if r["relative_lift"] is None else f"{r['relative_lift']:+.1%}")
        m2.metric("p-value", f"{r['p_value']:.4f}")
        m3.metric("P(B beats A)", f"{r['bayes']['prob_b_beats_a']:.1%}")
        if r["significant"]:
            st.success("Statistically significant.")
        else:
            st.info("Not statistically significant at this level.")
        st.caption(f"{1 - alpha:.0%} CI for the difference: {r['ci'][0] * 100:+.2f} pp to {r['ci'][1] * 100:+.2f} pp")
        if r["srm"]["mismatch"]:
            st.error("Sample ratio mismatch: the traffic split looks broken. Do not trust this result.")
        for w in r["warnings"]:
            st.warning(w)
        xs, (da, db) = posterior_curves(int(k_a), int(n_a), int(k_b), int(n_b))
        st.line_chart(pd.DataFrame({"A": da, "B": db}, index=xs))
        st.caption("Posterior distributions of each conversion rate. Less overlap means more certainty.")

with tab_size:
    base = st.number_input("Baseline conversion rate (%)", 0.1, 99.0, 10.0, 0.5) / 100
    mde = st.number_input("Smallest relative lift worth detecting (%)", 1.0, 500.0, 10.0, 1.0) / 100
    power_ = st.select_slider("Power", [0.7, 0.8, 0.9], value=0.8)
    daily = st.number_input("Daily visitors (optional)", 0, value=0, step=500)
    try:
        s = sample_size(base, mde, 0.05, power_)
        st.metric("Visitors needed per variant", f"{s['n_per_variant']:,}")
        st.write(f"Detects a move from **{s['baseline']:.2%}** to **{s['target']:.2%}**. Total: {s['total']:,} visitors.")
        if daily:
            st.write(f"At {int(daily):,} visitors a day that is about **{days_needed(s['n_per_variant'], int(daily))} day(s)**.")
    except ValueError as e:
        st.error(str(e))

with tab_srm:
    sa = st.number_input("Visitors in A", 1, value=5000, step=100, key="sa")
    sb = st.number_input("Visitors in B", 1, value=5200, step=100, key="sb")
    ratio = st.slider("Intended share for A", 0.05, 0.95, 0.5, 0.05)
    s = srm_check(int(sa), int(sb), ratio)
    st.write(f"z = {s['z']:.3f}, p-value = {s['p_value']:.4g}")
    (st.error if s["mismatch"] else st.success)(
        "Mismatch: the traffic did not split as intended." if s["mismatch"] else "No evidence of a broken split.")
