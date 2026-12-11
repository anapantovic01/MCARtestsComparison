# Comparison of MCAR Tests

## Project Overview

This project presents a comparative simulation study of four statistical tests for assessing the Missing Completely at Random (MCAR) assumption:

- Little's test
- Aleksić's generalized MCAR test
- PKLM test
- Jamshidian–Jalal test

The aim is to evaluate and compare their empirical Type I error rates under the MCAR mechanism and their statistical power under MAR and MNAR mechanisms.

## Simulation Design

The simulation study considers:

- **Distributions:** independent normal, correlated normal, chi-squared, exponential and Student's t-distribution with 2 degrees of freedom.
- **Sample sizes:** 100 and 600.
- **Data dimensions:** 5 and 20 variables (2X3Y and 10X10Y).
- **Missing data mechanisms:** MCAR, MAR-RANK, MAR-1-to-9 and MNAR.
- **Missingness rates:** 3%, 6%, 12%, 18%, 24% and 30%.
- **Monte Carlo replications:** 1000.
- **Significance level:** 0.05.

## Repository Contents

- R scripts used to conduct the simulations.
- Excel files containing simulation results and comparative graphs.
- Research presentation in PDF format.

## Research Context

The results of this study were obtained as part of a research internship at the Laboratory for Mathematics, Faculty of Organizational Sciences, University of Belgrade.

The project was prepared for the 16th Symposium of Mathematics and Applications, Faculty of Mathematics, University of Belgrade.

## Authors

Ana Pantović and Marija Radovanović

Students of Statistics, Financial and Actuarial Mathematics

Faculty of Mathematics, University of Belgrade, Serbia
