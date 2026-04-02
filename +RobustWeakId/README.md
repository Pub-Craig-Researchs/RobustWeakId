
# Robust Weak Identification Package

A MATLAB package for robust inference on fractionally integrated time series models, dealing with weak identification issues as described in:
*Li, J., Phillips, P. C. B., Shi, S., & Yu, J. (2023). Weak Identification of Long Memory with Implications for Volatility Modeling.*

## Installation

Ensure the parent folder of `+RobustWeakId` is on your MATLAB path.

## Quick Start (Universal Example)

The **recommended** starting point is `example_general_usage.m`. This single script demonstrates:

1. **Synthetic Data Generation**: Creating a fractionally integrated time series.
2. **Model Setup**: initializing `RobustWeakId.Model`.
3. **Grid Configuration**: Setting up `Alpha`, `d`, and `Beta` grids.
4. **2D Analysis**: Standard Alpha vs d plot.
5. **3D Analysis**: Expanding the grid to include Beta and plotting the 3D confidence set automatically.
6. **Projection**: Visualizing the Alpha vs Beta relationship by projecting out `d`.

### Basic Code Snippet

```matlab
% 1. Load Data (numeric vector)

```matlab
% 1. Load Data (numeric vector)
y = randn(500, 1); 

% 2. Initialize Model
model = RobustWeakId.Model(y);
% Optional: Set significance level (default 0.05)
model.SignificanceLevel = 0.05;

% 3. Set Parameters Checks
% Define the grid search range for Alpha (AR parameter) and d (Long Memory)
model.Grids.alpha = -0.9:0.1:0.9;
model.Grids.d = -0.5:0.1:1.0;
model.Grids.beta = 0; % Nuisance parameter (e.g. drift)

% 4. Run Analysis
results = model.run();

% 5. Visualize
figure;
results.plot(); % Plots 2D confidence region
results.summary(); % Prints confidence intervals
```

See `example_general_usage.m` for a complete runnable script with synthetic data.

## Features

### 1. Robust Confidence Sets

The package constructs confidence sets by inverting robust tests (e.g., Lagrange Multiplier). It naturally handles cases where parameters are weakly identified, resulting in wide or unbounded confidence intervals.

### 2. Disjoint Confidence Sets & Multiple Intervals

If the data is consistent with multiple distinct regions of the parameter space, the package will identify and report them.
Output example from `results.summary()`:

```text
  d range: [0.1, 0.2] U [0.5, 0.6]
```

This indicates the true parameter $d$ could be in either interval.

### 3. Custom Residuals Functions

You can define your own residual generation logic for non-standard models. This allows you to test parameters in arbitrary non-linear models.

```matlab
% Define custom parameters
model.Grids.myParam = 1:5;
model.Grids.gamma = 0.1:0.1:0.5;

% Define residual function
model.CustomResidualFcn = @(data, params) data - params.myParam * exp(-params.gamma);

results = model.run();
```

See `example_custom_residuals_explained.m`.

### 4. Dynamic Parameters

You are not limited to `alpha`, `d`, and `beta`. You can name your parameters arbitrarily in `model.Grids`. The package will perform an N-dimensional grid search over all fields defined in the struct.

### 5. Plotting Options

- **2D Plot**: Default for 2-parameter models.
- **3D Plot**: Automatically used for 3-parameter models.
- **Projection**: You can select specific dimensions to plot.

```matlab
results.plot();             % Automatic
results.plot([], [1 3]);    % Plot Dim 1 vs Dim 3
results.plot([], [1 2 3]);  % Explicit 3D plot
```

## Structure

- **`+RobustWeakId/Model.m`**: Main class for configuration and execution.
- **`+RobustWeakId/Results.m`**: Container for test results, providing visualization (`plot`) and summary (`summary`) methods.

## Examples

- `example_general_usage.m`: Standard usage with synthetic data.
- `example_custom_grid_usage.m`: dynamic parameter grids.
- `reproduce_Shi_WeakFAR.m`: Reproduction of Paper Results.
