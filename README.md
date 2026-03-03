## Nonlinear U.S. flood responses to changing atmospheric CO<sub>2</sub>
This repository provides the data sources and code used for the manuscript:
> Maebius, S., Kim, H., Villarini, G., Yang, W., Mitevski, I., Vecchi, G. & McCollum, J. (2026) "Nonlinear U.S. flood responses to changing atmospheric CO<sub>2</sub>" (in preparation).

### Data
- [`USGS`](http://waterdata.usgs.gov/nwis/): Streamflow and basin boundary data for CONUS
- [`PRISM`](https://prism.oregonstate.edu/historical/): monthly precipitation and temperature observations
- [`CMIP6`](https://esgf-node.llnl.gov/search/cmip6/): CO<sub>2</sub> climate experiments

### Code

The following scripts provide the source code for simulating floods under various levels of CO<sub>2</sub> based on the statistical models from
> Kim, H., Villarini, G., & Maebius, S. (2025). "Changes in the frequency of flood events across the United States detectable by the middle of this century", *Earth's Future*
>
> Kim, H., Villarini, G., McCollum, J. & Maebius, S. (2026). "Projected Changes in Peak Discharge Globally across Different Scenarios", *Earth's Future* (submitted) 

as well as the code for creating the figures. The code for bias correction and simulation is also available in [Zenodo](https://zenodo.org/records/17208927).
- `Code01_BiasCorrection_eqm.R`: Code used to bias correct climate model precipitation and temperature outputs with reference to PRISM observations.
- `Code02_Calculate_FloodCount.R` and `Code02_Calculate_FloodMagnitude.R`: Code used to simulate flood frequency and flood magnitude for a given level of atmospheric CO<sub>2</sub>.
- `Code03_TTest_PreindustrialComparison.R` and `Code03_KSTest_HistoricalFloodComparison.R`: Code used to conduct statistical hypothesis tests comparing simulated floods to preindustrial floods and historical floods.
- `Code04_FigureXX.R`: Code to create the main figures.
- `Code05_SupplementalFigureXX.R`: Code to create the supplemental figures.