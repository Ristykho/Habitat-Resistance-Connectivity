Please refer to the files included in the GitHub repository.

Graph Connectivity Workflow

Creating habitat and resistance layers

The script 1_building habitat_resistance.R is used to create habitat and resistance layers at a 10 m resolution based on the Land Use and Land Cover (LULC) data. You will need the LULC raster as input, along with the Excel spreadsheet defining the habitat and resistance layer parameters. The script will generate the habitat and resistance layer folders.

Running Graph Connectivity

Once the habitat and resistance layers have been created, you can run the 2_Graph connectivity script. This script uses params.csv, which contains the predefined threshold parameters for the connectivity analysis.

Generating maps

The mapplot script can be used to generate and export maps of the connectivity results.

Required files and software

Please create a working directory containing the following files:
Graphab2.8.8.jar (make sure Java is installed and running)
Habitat and resistance layer.xlsx
params.csv
The R scripts

Alternative workflow:

If you prefer not to run the processes separately, you can use input-outputconnectivity_6oct.R, which combines the input preparation and output connectivity processes into a single workflow.

Sensitivity Analysis Workflow

Defining parameters

Set up the parameter combinations in params_sensitivity.xlsx.

Running sensitivity analysis

Run the sensitivity analysis script. You can modify the code as needed to accommodate the connectivity metrics you intend to use.

Plotting species results

Generate plots for all species to compare the sensitivity analysis results.

Visualising summary results

Generate summary visualisations to present the overall sensitivity analysis results.
