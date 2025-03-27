# Variogram Anisotropy Detection & Co-Kriging for Pb and Zn

This OCTAVE script performs **variogram analysis** and **co-kriging modeling** for lead (Pb) and zinc (Zn) geostatistical data. It first detects anisotropy in the spatial structure of each variable using directional variograms, fits ellipses to determine anisotropy parameters, and then conducts both isotropic and anisotropic co-kriging.

---

## Input Data

- `DEDGA.mat`:
  - `DEDN` matrix should include at least four columns:
    1. **X** coordinate
    2. **Y** coordinate
    3. **Pb (Lead)** values
    4. **Zn (Zinc)** values

---

## Methodology

### 1. **Anisotropy Detection**
- Uses directional variograms in 4° increments (0° to 180°).
- Fits ellipses to the variogram rose diagrams for Pb, Zn, and Pb-Zn cross-variogram.
- Estimates anisotropy parameters (major/minor axis and orientation angle θ).
- Plots rose diagrams using `polar` plots.

### 2. **Ellipse Fitting**
- Optimization via `fmincon` is used to fit ellipses to the directional variogram data.
- Outputs parameters `[a, b, θ]` corresponding to:
  - `a`: major range
  - `b`: minor range
  - `θ`: anisotropy angle (in radians and degrees)

### 3. **Isotropic Variogram Calculation**
- Sets angular tolerance to π/2 to simulate isotropic conditions.

### 4. **Co-Kriging**
- Uses previously calculated variogram and cross-variogram models.
- Applies both isotropic and anisotropic co-kriging via:
  - `SOK_CV` – Isotropic
  - `SOK_CVAn` – Anisotropic
- Coregionalization matrix `B` defines cross-covariances between variables.

---

## Output Files

- `VarioParam.mat`: Contains both anisotropic and isotropic variogram model parameters.
- Console Output:
  - Displays fitted ellipse parameters for Pb, Zn, and Pb-Zn
  - Prints co-kriging results

---

## Visualization

The script generates 3 polar plots showing the directional variograms:
1. **Pb Variogram Rose**
2. **Zn Variogram Rose**
3. **Pb-Zn Cross-variogram Rose**

---

## Dependencies

The following custom functions **must be available in your OCTAVE path**:
- `var_hce_an`
- `var_hce_cr_an`
- `ellip`
- `SOK_CV`
- `SOK_CVAn`
- `spatial_cov`
- `CovMat`
- `CovMat_Cu`
- `CovMatAn`
- `CovMat_CuAn`
- `EmpeirvarD`

---

To run this project, ensure the following are installed in your MATLAB environment:

### MATLAB Toolboxes

- **Statistics and Machine Learning Toolbox**
  - Used for spatial distance calculations and nearest neighbor searches (e.g., `pdist2`, `knnsearch`).
- **Optimization Toolbox**
  - Used for parameter fitting (e.g., `fmincon`, `fminunc`).

### External Dependency

- **[Manopt Toolbox](https://www.manopt.org)**
  - Required for spherical manifold operations using the `spherefactory` function.
  - Install by cloning the repo or downloading manually:
    ```bash
    git clone https://www.manopt.org
    ```