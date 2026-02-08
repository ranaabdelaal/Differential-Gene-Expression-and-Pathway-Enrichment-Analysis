# Function #1

import numpy as np
from scipy import stats

def check_normality(control_data, tumor_data):

    """ This function performs a gene-wise Shapiro-Wilk test to check for normal distribution. """

    results = []
    num_genes = control_data.shape[0]
    
    print(f"Starting normality check for {num_genes} genes...")

    for i in range(num_genes):
        # Use .iloc to access rows by their integer position
        gene_ctrl = control_data.iloc[i, :]
        gene_tumr = tumor_data.iloc[i, :]
        
        # Shapiro-Wilk test
        # Note: Shapiro-Wilk requires at least 3 samples per group
        _, p_ctrl = stats.shapiro(gene_ctrl)
        _, p_tumr = stats.shapiro(gene_tumr)
        
        # If both groups are normal, we mark as True
        is_normal = (p_ctrl > 0.05) and (p_tumr > 0.05)
        results.append(is_normal)
    
    results_array = np.array(results)
    num_normal = np.sum(results_array)
    
    print(f"Normality check done! Normal: {num_normal} | Non-normal: {num_genes - num_normal}")
    return results_array # Return this so you can use it later!




# Function #2

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, mannwhitneyu
from statsmodels.stats.multitest import multipletests

def stattest_twogroup(
    tumor_data,
    control_data,
    normal=True, 
    var="unequal",
    fdr_threshold=0.05):
    
    """
    Performs statistical testing between two groups using a T-test (parametric data) 
    or Mann-Whitney U test (non-parametric data), followed by Benjamini-Hochberg FDR correction.

    Returns:
    -------
    test_stats : ndarray (The T-statistic or U-statistic for each gene)
    p_values   : ndarray (The raw p-values)
    adj_pvals  : ndarray (The FDR-adjusted p-values/q-values)
    """
    
    p_values = []
    test_stats = []

    if normal:
        # T-test is vectorized (fast)
        equal_var = (var == "equal")
        t_stat, p_vals = ttest_ind(
            tumor_data,
            control_data,
            axis=1,
            equal_var=equal_var,
            nan_policy='omit' # Safely handles any missing values
        )
        test_stats = t_stat 
        p_values = p_vals

    else:
        # Mann–Whitney U test (Needs .iloc for DataFrames)
        for i in range(tumor_data.shape[0]):
            stat, p = mannwhitneyu(
                tumor_data.iloc[i, :], # Use .iloc for positional indexing
                control_data.iloc[i, :],
                alternative="two-sided"
            )
            test_stats.append(stat)
            p_values.append(p)

        test_stats = np.array(test_stats)
        p_values = np.array(p_values)

    # FDR correction (Benjamini-Hochberg)
    _, adj_pvals, _, _ = multipletests(
        p_values, alpha=fdr_threshold, method="fdr_bh"
    )

    return test_stats, p_values, adj_pvals



# Function # 3

import pandas as pd

def create_deg_dataframe(genes, log2fc, fc, stats, pvals, adj_pvals, fc_thr=1, p_thr=0.05):

    """
    Classifies genes by the type of gene change based on adjusted P_value and log2FC 
    and organizes all statistical results into a structured pandas DataFrame.
    """
    
    # 1. Internal logic to classify each gene
    def classify(f, p):
        if p < p_thr and f >= fc_thr:
            return "over-expressed"
        elif p < p_thr and f <= -fc_thr:
            return "down-expressed"
        else:
            return "equally-expressed"

    # 2. Apply classification to all genes
    change_type = [classify(f, p) for f, p in zip(log2fc, adj_pvals)]

    # 3. Build and return the DataFrame
    return pd.DataFrame({
        'Gene': genes,
        'log2FC': log2fc,
        'FC': fc,
        't_stat': stats,
        'P_value': pvals,
        'adj_P_value': adj_pvals,
        'Change': change_type
    })