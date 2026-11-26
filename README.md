# adasm-matlab-clustering-quality-of-life
MATLAB implementation of a clustering and dimensionality reduction on 60 cities sampled from the Numbeo 2024 Quality of Life data (9 indicators). The analysis compares tandem PCA + K-means with reduced, factorial, double K-means and CDPCA.

## Description
Individual project for the course Advances in Data Analysis and Statistical Modelling. The data are nine quality-of-life
indicators (Numbeo, mid-2024) for 178 cities. I draw a random sample of 60 cities,
standardise the variables and apply:
- hierarchical clustering variants (WSPP, WSP, PD) with 2 to 8 clusters
- PCA followed by K-means (tandem analysis)
- Reduced K-means, Factorial K-means, Clustering and Disjoint PCA (CDPCA) and Double K-means

The methods are compared with the pseudo-F index, silhouette values, explained variance
and contingency tables between the resulting partitions. An evaluation of the results obtained is presented in the 
Word file `INDIVIDUAL PROJECT.docx`

## Requirements
MATLAB, Statistics and Machine Learning Toolbox.
The script uses functions from the course by Prof. Maurizio Vichi
(WSPP, WSP, PD, psF, kmeansVICHI, REDKM, FKM, CDPCA, DKM, Verultrametrica).
They are not included in this repository.

## Files
- `quality_of_life_script.m`: the full script
- `QLCit24.m`: the data already translated into matrix form for MATLAB  
- `INDIVIDUAL PROJECT.docx`: the result's evaluation
