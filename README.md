# Beyond Accuracy — Monthly Rainfall Forecasting

## Overview

This repository provides the MATLAB implementations of two stochastic modelling approaches evaluated in the associated scientific article:

- **DHR-SDP:** Dynamic Harmonic Regression with State-Dependent Parameters.
- **ARX-SDP:** Autoregressive model with exogenous inputs and State-Dependent Parameters.

Both implementations are configured for single-origin multiple-step-ahead monthly rainfall forecasting.

## Repository structure

- `DHR_SDP_Labrado_Reproducibility`: DHR-SDP forecasting routine, input datasets and documentation.
- `ARX_SDP_Labrado_Reproducibility`: ARX-SDP forecasting routine, input datasets and documentation.

## Data availability

A subset of the rainfall observations and the corresponding climate predictors is provided to facilitate independent examination of the computational implementation and reproduction of demonstration experiments.

The complete observational rainfall dataset cannot be made publicly available due to data-sharing restrictions established by the Ecuadorian National Institute of Meteorology and Hydrology (INAMHI).

## Computational requirements

Both algorithms require MATLAB and the SDP estimation routine. Further instructions are provided in the README files within each model directory.

## Purpose

This repository aims to enhance methodological transparency, computational reproducibility and confidence in the reported scientific findings.
