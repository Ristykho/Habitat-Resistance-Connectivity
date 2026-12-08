Please see the file included in the github:

For creating Graph Connectivity:

1. 1_building habitat_resistance.R is defined as creating habitat and resistance layer with the resolution 10M that are based from LULC. You need to have LULC as input and spreadsheet that define habitat and resistance layer files. This will extract habitat and resistance folder

2. 2_Graph connectivity can be run after habitat and resistance layer created with params.csv that defined the threshold already

3. mapplot can be created to extract maps.

Please create the workspace with this data:
Graphab2.8.8.jar (make sure you have Java running as well)
Habitat and resistance layer.xlsx
params.csv
R scripts

If you do not want to separate the process, we have include the input-output connectivity process in input-outputconnectivity_6oct.R

For sensitivity analysis:
1. Please create parameter in the params_sensitivity.xlsx
2. Run sensitivity analysis, changed the code as you wish for the metric you will be used
3. Plot all species
4. Visualize summaries
