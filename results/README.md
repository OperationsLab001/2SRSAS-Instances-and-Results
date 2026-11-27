# Results by manuscript table

| Manuscript | Files | Unit of observation |
|---|---|---|
| Table 3 and experimental settings | [Parameters](experimental_parameters.csv), [seed mapping](seed_mapping.csv), [uncertainty budgets](uncertainty_budgets.csv) | Parameter, base instance or size class |
| Table 4 | [BD and IBBC](algorithm_BD_IBBC.csv), [improvement summary](algorithm_improvement_summary.csv) | Configuration means and reductions by uncertainty budget |
| Table 5 | [Ablation by configuration](ablation_detailed.csv), [summary](ablation_summary.csv) | Size class, scenario count and algorithm variant |
| Table 6 | [Out-of-sample evaluations](out_of_sample_detailed.csv), [summary](out_of_sample_summary.csv) | Configuration and planning model |
| Table 7 | [Robustness parameter grid](robustness_parameter_grid.csv) | Size class, uncertainty budget and deviation factor at 32 scenarios |
| Table 8 | [Baseline cost components](cost_components.csv), [relative savings](cost_repricing.csv), [break-even multipliers](cost_break_even.csv) | Fixed-policy comparison of SRO with DET, SP and RO |
| Appendix E, Table E.9 | [Validation runs](../small_validation/results.csv), [complete case records](../small_validation/verification.json) | Individual case and solution method |

The entries in Tables 4–7 summarize groups of ten benchmark instances. Appendix E has individual solve records for each of the seven validation cases.

For Table 8, let S be a policy's baseline staffing expenditure and R the sum of its emergency-capacity, abandonment and backlog expenditures. At staffing-price multiplier chi, its repriced average cost is chi × S + R. The reported percentage saving is 100 times the difference between the comparator's repriced cost and SRO's, divided by the comparator's repriced cost. The break-even multiplier is (R_comparator − R_SRO) / (S_SRO − S_comparator). All three thresholds extrapolate beyond the evaluated interval of 0.50 to 2.00 with the policies held fixed.
