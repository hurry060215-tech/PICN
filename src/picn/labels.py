"""Paper display labels. Historical method keys remain in data and model objects."""
DISPLAY_NAME = "PRIES"
FULL_NAME = "Predicting Responses to Interventions in Extracellular Signaling"
METHOD_LABELS = {
    "ridge": DISPLAY_NAME,
    "Ridge": DISPLAY_NAME,
    "PICN-Ridge": DISPLAY_NAME,
    "ols": "OLS",
    "Joint_OLS": "OLS",
    "OLS_exact": "OLS",
    "PICN-OLS": "OLS",
    "full_experimental": "NNLS+L2",
    "Full_NNLS_Ridge": "NNLS+L2",
    "Full_PICN": "NNLS+L2",
    "PICN-NNLS": "NNLS+L2",
    "fixed_amplitude": "Fixed reference",
    "Independent": "Independent",
    "Indep_OLS": "Independent",
    "Indep_Q_sum": "Non-negative independent",
    "ElasticNet": "Elastic Net",
    "NicheNet_v2": "NicheNet v2",
}


def display_name(key):
    """Resolve an explicit solver key, leaving unknown labels and ambiguous acronyms intact."""
    return METHOD_LABELS.get(key, key)

