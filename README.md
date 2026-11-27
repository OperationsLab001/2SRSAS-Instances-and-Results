# 2SRSAS experimental data and results

Materials accompanying *Integrated Staffing and Scheduling for a Multiclass Service System under Arrival-Rate Uncertainty: A Two-Stage Scenario-Based Robust Optimization Approach*.

## 1. Experimental inputs

The study covers 30 base instances across three size classes. The NumPy files in `instances/` provide the shift, skill, cost and demand arrays for the public benchmark. Supplementary Section S1.1 identifies the planning-instance collection used in the study under `Data/model_parameter_txt/` in the supplementary deposit. The two collections use corresponding class and replicate indices but contain different demand arrays. For Tables 4–7 the available records identify the experimental configuration and its reported mean. For Table 8 the baseline cost components are the inputs to the fixed-policy calculation.

The seven instances used for the independent optimality experiment in Appendix E are included in this archive, together with the results and returned plans for every case and method.

## 2. Files by manuscript section

| Manuscript location | Files | Contents |
|---|---|---|
| Section 6.1 and Table 3 | [Benchmark instances](instances/) and [experimental parameters](results/experimental_parameters.csv) | Three size classes, ten replicates per class, four training scenario counts |
| Tables 4–8 | [Results index](results/README.md) | Algorithm comparisons, ablation results, out-of-sample evaluations and fixed-policy price sensitivity |
| Section 6.1 and Appendix E, Table E.9 | [Small-instance results](small_validation/results.csv), [inputs and returned plans](small_validation/verification.json), [verification script](small_validation/verify.py) | Seven cases evaluated by the extensive formulation (EF), BD and IBBC |

The case IDs A0–A2 and B0–B3 identify the Appendix E experiments. The JSON file records each case's inputs, all 21 solutions, certified bounds and primal recourse evaluations by demand pattern. The CSV contains one row per case and method. To repeat the comparisons, copy the small_validation directory to a working directory and run the following command with Python 3.12, gurobipy 13.0.2 and a working Gurobi license. The script writes results.csv and verification.json beside itself.

~~~sh
python small_validation/verify.py
~~~

Sections 3–10 describe the NumPy file layout. Instance IDs b01–b10, b11–b20 and b21–b30 identify the small, medium and large classes, respectively.

## 3. Python loading example

```python
import json
import numpy as np

path = "instances/medium/2SRSAS_medium_b11_I5_J10_T24_S40.npz"

with np.load(path, allow_pickle=False) as d:
    meta = json.loads(str(d["metadata_json"]))
    A = d["compatibility_A"]
    mu = d["mu_service_rate"]
    tau = d["tau_service_requirement"]
    rho = d["rho_capacity_factor"]
    coverage = d["shift_coverage"]
    nominal32 = d["train_nominal_Omega32"]
    test = d["test_demand_1000"]

print(meta["dimensions"])
print(A.shape, nominal32.shape, test.shape)
```

No `pickle` objects are used. `allow_pickle=False` is sufficient.

## 4. Core arrays in every instance

### Sets and dimensions

* `I_index`: employee-type indices, zero based.
* `J_index`: customer-class indices, zero based.
* `T_index`: period indices, zero based.
* Dimensions are also stored in `metadata_json`.

### Skill compatibility and service parameters

* `compatibility_A` — shape `(I,J)`, entries 0/1.
* `mu_service_rate` — shape `(I,J)`, generated from `U[0.8,1.5]`.
* `tau_service_requirement` — shape `(I,J)`, `1/mu`.
* `rho_capacity_factor` — shape `(I,T)`, generated from `U[0.75,1.00]`.
* `cO_emergency_cost` — shape `(I,T)`, generated from `U[20,40]`.
* `pA_abandonment_penalty` — shape `(J,)`, generated from `U[80,150]`.
* `pR_backlog_penalty` — shape `(J,)`, generated from `U[10,30]`.

The baseline compatibility matrix is generated with target probability `phi=0.50`, then repaired in the documented order: first empty customer-class columns, then empty employee-type rows.

### Shift data

Each class contains exactly the documented average number of feasible shifts per employee type (`S=20`, `40`, or `60`). A shift is a consecutive block of 2, 4, 6, or 8 periods.

* `shift_type` — employee type owning each shift.
* `shift_local_id` — shift id within its employee type.
* `shift_start_0based` — first covered period.
* `shift_length` — number of consecutive covered periods.
* `cS_shift_cost` — shift-assignment cost, generated from `U[80,140]`.
* `shift_coverage` — shape `(number_of_shifts,T)`, binary coverage matrix.

For a shift row `s`, `shift_coverage[s,t]` is the stored version of `a_ist`.

### Baseline demand

* `b_class_demand_level` — class-specific level `b_j ~ U[4,6]`.
* `h_time_profile` — `1 - 0.30*cos(2*pi*(t-0.5)/T)`.
* `lambda0_baseline_demand` — shape `(J,T)`, `b_j*h_t`.

### Correlation structure

* `Sigma_J` — cross-class correlation matrix with off-diagonal correlation `0.30`.
* `Sigma_T` — temporal AR-like correlation matrix with element `0.60^|t-t'|`.
* `sigma_lambda = 0.20` is stored in `metadata_json`.

Nominal scenario demand is generated by

```text
bar_lambda[j,t] =
    max(1, round(lambda0[j,t] * (1 + 0.20 * epsilon[j,t])))
```

with Gaussian perturbations having covariance `Sigma_J ⊗ Sigma_T`.

This release uses NumPy `rint` for the documented rounding operation.

## 5. Scenario sets

Each NumPy instance stores four training samples:

* `train_nominal_Omega8`
* `train_nominal_Omega16`
* `train_nominal_Omega32`
* `train_nominal_Omega64`

They are drawn sequentially from the documented training seed

```text
seed_train(b) = 2026 + 1000*b
```

and therefore are not nested prefixes of one 64-scenario array.

Corresponding equal scenario probabilities are stored as:

* `scenario_probability_Omega8`
* `scenario_probability_Omega16`
* `scenario_probability_Omega32`
* `scenario_probability_Omega64`

with every probability equal to `1/|Omega|`.

## 6. Robust uncertainty parameters

The documented deviation factors are

```text
alpha ∈ {0.10, 0.20, 0.30}
```

with baseline `alpha=0.20`.

For every scenario-set size, the archive stores the explicit deviation tensor

```text
hat_lambda = alpha * train_nominal
```

under names such as:

* `hat_lambda_alpha010_Omega32`
* `hat_lambda_alpha020_Omega32`
* `hat_lambda_alpha030_Omega32`

The documented budget factors are

```text
q ∈ {0.10, 0.20, 0.30}
Gamma = floor(q*J*T)
```

and the explicit integer budgets are stored under names such as:

* `Gamma_q010_Omega32`
* `Gamma_q020_Omega32`
* `Gamma_q030_Omega32`

For the three classes these equal:

|Class|J*T|q=0.10|q=0.20|q=0.30|
|-|-:|-:|-:|-:|
|3-6-12-20|72|7|14|21|
|5-10-24-40|240|24|48|72|
|8-15-24-60|360|36|72|108|

## 7. Staffing bounds and emergency-capacity limits

For each scenario-set size, the file stores:

* `mean_train_demand_OmegaN`
* `bar_tau_OmegaN`
* `bar_rho_OmegaN`
* `N_ref_OmegaN`
* `N_min_OmegaN`
* `N_max_OmegaN`
* `O_emergency_limit_OmegaN`

The formulas are:

```text
bar_lambda[j,t] = mean of nominal scenario demand
bar_tau[j]      = average tau[i,j] over compatible employee types
bar_rho[t]      = average rho[i,t] over employee types

N_ref = ceil(
    max_t sum_j bar_tau[j] * bar_lambda[j,t] / bar_rho[t]
)

N_min = ceil(0.8 * N_ref)
N_max = ceil(1.4 * N_ref)
```

The baseline emergency-capacity limit is

```text
O[i,t] =
    0.25 * sum_{j compatible with i} tau[i,j] * bar_lambda[j,t]
```

so `kappa=0.25`.

Because the manuscript explains that changing `|Omega|` may change sample-calibrated DET/RO inputs and physical bounds, these derived arrays are stored separately for each training scenario size.

## 8. Out-of-sample demand

Each instance stores

* `test_demand_1000` — shape `(1000,J,T)`.

It is generated from the same correlated demand process using the independent documented testing seed

```text
seed_test(b) = 2026 + 1000*b + 500.
```

The same test set can therefore be used to evaluate DET, SP, RO, and SRO for the base instance.

## 9. Additional experimental constants

`metadata_json` records:

* master seed `2026`;
* `sigma_lambda=0.20`;
* `rho_T=0.60`;
* `rho_J=0.30`;
* baseline `phi=0.50`;
* baseline `kappa=0.25`;
* `alpha = {0.10,0.20,0.30}`;
* `q = {0.10,0.20,0.30}`;
* cost-ratio values `chi = {0.50,0.75,1.00,1.25,1.50,2.00}`;
* skill-flexibility sensitivity targets `{0.25,0.40,0.55,0.70,0.85,1.00}`;
* `N_test=1000`;
* time limit `3600 s`;
* target relative optimality tolerance `1e-4`;
* `epsilon_score=epsilon_lazy=1e-5`.

The solver settings are retained as experiment metadata; they are not structural coefficients of the mathematical instance.

## 10. Units

The files follow the dimensional interpretation in the manuscript:

* demand: customer-demand units arriving in a period;
* `mu`: customer-demand units served per unit of effective working time;
* `tau=1/mu`: effective working time required per unit of demand;
* `rho`: dimensionless effective-capacity factor;
* `O`: effective working-time capacity units.

The physical-parameter generator and seed for each NumPy file are recorded in its metadata_json field under physical_parameter_rng.
