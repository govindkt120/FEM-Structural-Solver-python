# FEM-Structural-Solver-python

A 1D Finite Element Method (FEM) solver written from scratch in Python (NumPy & Matplotlib) to analyze a linearly tapered axial bar subjected to combined distributed and point loads, complete with a reaction force equilibrium check and analytical validation.

## Features
- Arbitrary mesh discretization (n_element linear 1D bar elements)
- Linearly tapered cross-section approximated using element average area
- Automated global stiffness matrix assembly and consistent nodal load vector for distributed loads
- Fixed-end reaction force calculation (R = Ku - F) to verify global equilibrium
- Analytical solution overlay for displacement, stress, and stress–strain verification with tip error calculation
- Multi-panel visualization (Displacement, Stress, and Stress–Strain plots)

## Governing Equations & Formulation
For a 1D bar of length L with Young's modulus E, cross-sectional area A(x) = A_1 - \(A_1 - A_2)x/L, distributed load intensity q, and tip load P:

- ## Element stiffness matrix

- (average area A) = (A[i] + A[i+1])/2
  k^(e) =A(avg)*E*l_e* [[1 -1],[-1 1]]

- ## Consistent element load vector:
  f^(e) = (q l_e/2) [[1][1]]

- ## Analytical validation
  $$\sigma_{\text{exact}}(x) = \frac{P_{\text{tip}} + q(L - x)}{A_1 - c x}$$
  $$u_{\text{exact}}(x) = \frac{1}{E c} \left[ qx + \left(P_{\text{tip}} + qL - \frac{q A_1}{c}\right) \ln\left(\frac{A_1}{A_1 - cx}\right) \right]$$

## Default Test Case
| Parameter | Value |
| :--- | :--- |
| Total Length (L)= |1000 mm |
| Number of Elements= |10 |
| Young's Modulus(E)= |200,000 MPa|
| Fixed-End Area(area1)= |500.0 mm² |
| Free-End Area (area2)= |200.0 mm² |
| Distributed Load (q)= |10.0 N/mm |
| Tip Point Load (P)= |5000.0 N |

**Verification Output:**
- ## Reaction force at fixed end:15000.00 N (matches total applied load (qL + P) = 15000 N)

## Results
![1D Tapered Bar FEM Results](results.png)

## How to Run
1. Install the required libraries:
   ```bash
   pip install numpy matplotlib
