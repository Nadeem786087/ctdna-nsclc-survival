"""Synthetic regression checks for audit preprocessing; not biological validation."""
import importlib.util
import tempfile
from pathlib import Path
import pandas as pd
import numpy as np

spec = importlib.util.spec_from_file_location("preprocess", Path(__file__).with_name("03_preprocess_chip.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    ids = [f"p{i}" for i in range(1, 8)]
    samples = [f"s{i}" for i in range(1, 8)]
    pd.DataFrame({"patientId": ids, "OS_MONTHS": [12]*7, "OS_STATUS": ["1:DECEASED"]*6 + ["unknown"]}).to_csv(root / "clinical_patient.csv", index=False)
    pd.DataFrame({"patientId": ids, "sampleId": samples, "GENE_PANEL": ["ctDx_lung_panel"]*7, "AGE_AT_SEQ_REPORTED_YEARS": [None]*7}).to_csv(root / "clinical_sample.csv", index=False)
    rows = [("s1", "TP53", 10, 90), ("s2", "KRAS", 0, 0), ("s3", "DNMT3A", 5, 95), ("s5", "EGFR", 0, 100), ("s6", "KRAS", 10, 90), ("s6", "TP53", None, 90)]
    pd.DataFrame(rows, columns=["sampleId", "hugoGeneSymbol", "tumorAltCount", "tumorRefCount"]).to_csv(root / "mutations.csv", index=False)
    mod.preprocess_msk_cohort(str(root), str(root))
    result = pd.read_csv(root / "msk_nsclc_ctdna_audit.csv").set_index("sampleId")
    assert set(result.index) == set(samples[:6])
    assert np.isclose(result.loc["s1", "max_vaf"], 0.1)
    assert result.loc["s1", "mut_TP53"] == 1
    assert pd.isna(result.loc["s1", "mut_KRAS"])
    assert pd.isna(result.loc["s2", "max_vaf"])
    assert result.loc["s2", "reported_retained_call"] == 1
    assert pd.isna(result.loc["s3", "reported_retained_call"])
    assert pd.isna(result.loc["s4", "reported_retained_call"])
    assert result.loc["s5", "max_vaf"] == 0
    assert np.isclose(result.loc["s5", "log10_max_vaf"], -4)
    assert pd.isna(result.loc["s6", "max_vaf"])
    assert pd.isna(result.loc["s6", "vaf_halfmax_fraction"])
    mod.preprocess_msk_cohort(str(root), str(root), mask_genes=False)
    unmasked = pd.read_csv(root / "msk_nsclc_ctdna_audit_unmasked.csv").set_index("sampleId")
    assert np.isclose(unmasked.loc["s3", "max_vaf"], 0.05)
    assert unmasked.loc["s3", "reported_retained_call"] == 1
    pd.DataFrame([], columns=["sampleId", "hugoGeneSymbol", "tumorAltCount", "tumorRefCount"]).to_csv(root / "mutations.csv", index=False)
    mod.preprocess_msk_cohort(str(root), str(root))
    empty = pd.read_csv(root / "msk_nsclc_ctdna_audit.csv")
    assert empty["reported_retained_call"].isna().all()
    assert empty["log10_max_vaf"].isna().all()
    print("Synthetic preprocessing checks passed")