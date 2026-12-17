# infoprocap

![IPC Visualisations](./images/visualisations.jpg)
*Figure 1: Example IPC visualizations.*

A MATLAB package for computing **Information Processing Capacity (IPC)** of stationary memoryless systems from finite data using a multivariate orthonormal Legendre polynomial basis.

All classes are accessed through the `infoprocap` namespace, for example, `infoprocap.IPC`.

## Installation

Copy the `+infoprocap` folder into the root of your MATLAB project.

## Requirements

- MATLAB R2021a or later
- No additional toolboxes required for the core package
- Statistics and Machine Learning Toolbox required for the photonic example

## Package structure

```text
+infoprocap/
├── IPC.m       % Core IPC class
├── Plotter.m   % Visualization helpers
└── Utils.m     % Utility functions
```

## IPC class

`IPC` constructs a multivariate orthonormal Legendre product basis from the input signal and provides methods for raw capacity computation, thresholded capacity estimation, sample-size scans, basis lookup, and CSV export.

### Constructor

```matlab
ipc = infoprocap.IPC(u, max_deg)
```

#### Inputs

- `u` — input matrix of size `[sample_size x dimn]`, with values in `[-1, 1]`
- `max_deg` — maximum total degree used to generate the polynomial product basis

### Properties

| Property | Description |
|---|---|
| `sample_size` | Number of input samples |
| `basis_size` | Number of basis terms |
| `dimn` | Number of input dimensions |
| `max_deg` | Maximum total polynomial degree |
| `K` | Number of readouts used in the most recent estimation or scan |
| `u` | Input samples |
| `u_basis` | Individual Legendre basis values for every sample, dimension, and degree |
| `y` | Evaluated multivariate product basis terms |
| `degrees` | Multi-index degree table for the product basis |
| `threshs` | False-positive capacity thresholds |
| `basis_names` | Human-readable names of basis terms |
| `disp_prog` | Flag for command-window progress display |
| `alpha_g` | Global significance level, default 0.05 |

### Methods

#### `C = calcCap(X, sample_idxs, basis_idxs, use_bias)`

Computes raw capacities from a readout matrix.

**Arguments**
- `X` — readout matrix
- `sample_idxs` — optional subset of sample indices, default: all samples
- `basis_idxs` — optional subset of basis indices, default: all basis terms
- `use_bias` — optional flag to append a bias column of ones, default: `1`

#### `C = estCap(X, sample_idxs)`

Estimates capacities using significance thresholding combined with Richardson extrapolation. Requires an even number of samples.

**Arguments**
- `X` — readout matrix
- `sample_idxs` — optional subset of sample indices used for estimation

#### `initThresholds(X,sample_idxs)`

Computes theoretical false-positive thresholds for each basis term and stores them in `threshs` (sample_idxs is optional).

#### `[samps_arr, C_arr] = scanCap(X)`

Computes raw capacities while increasing the number of samples from `K + 1` up to `sample_size`.

#### `idx = nameToidx(name)`

Returns the basis index corresponding to a basis-term name.

#### `name = idxToname(idx)`

Returns the basis-term name corresponding to a basis index.

#### `exportCSV(C, filename)`

Exports IPC results to a CSV file containing a summary block, total capacity statistics, and one row per basis function with capacity and threshold values.

## Plotter class

`Plotter` is a static utility class for visualizing IPC results.

Both plotting methods accept a `filename` argument with the following behavior:

| Value | Behavior |
|---|---|
| `"no_plot"` | Skip plotting |
| `"no_save"` | Display the figure without saving |
| Any other string | Save the figure at 300 DPI |

### `Cm = Plotter.capMat(ipc,C, filename)`

Creates a 2D heatmap of capacity over polynomial degrees. Requires `dimn = 2`. Figure 1 (a)

### `Cd = Plotter.capBar(ipc,C, filename, y_lim)`

Creates a stacked bar chart of capacity by total degree, split into single-feature, two-feature cross, and higher-order interaction terms. Figure 1 (b)

## Utils class

`Utils` contains helper routines used by the package.

- `Utils.dispPerc(i, len)` — prints progress updates every 1%
- `Utils.stars_and_bars(n, k)` — enumerates degree multi-indices for basis construction

## Example

```matlab
rng(5);
N = 4096;
u = 2*rand(N,2)-1;
X = [u(:,1), u(:,2), u(:,1).*u(:,2), u(:,1).^2];

% Initialize IPC object from inputs u and with a Legendre product basis with maximum degree=8
ipc = infoprocap.IPC(u, 8);

% Raw capacities from readouts X
C_raw = ipc.calcCap(X);

% Estimated capacities with theoretical thresholding (Algorithm 1)
C_est = ipc.estCap(X);

% Basis lookup
idx = ipc.nameToidx("P_1(u_1)");
name = ipc.idxToname(idx);

% Export results
ipc.exportCSV(C_est, "ipc_results.csv");

% Plot capacities
infoprocap.Plotter.capBar(ipc,C_est);
```

See `example_photonic_elm.m` for a basic photonic-system example.

## References
Rahul Uma Ramachandran and Serge Massar. [Information Processing Capacity of Stationary Physical Systems: Theory, Data-Efficient Estimation Methods, and Photonic Demonstration](https://arxiv.org/abs/2605.19152). arXiv:2605.19152 (2026).

Joni Dambre, David Verstraeten, Benjamin Schrauwen, and Serge Massar, ["Information processing capacity of dynamical systems"](https://www.nature.com/articles/srep00514), *Scientific Reports* 2, 514 (2012).

