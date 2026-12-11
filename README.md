# Comparing-PopPK-PopPD-of-Bevacizumab
## Task 1

## Task 2

## Task 3 - Population Pharmacokinetics (PopPK)
<b>Main script:</b> `PKPDProject_Task3.m`

<b> Required files: </b>
- `VEGFAbeqns.m` - MATLAB function containing the model equations.

<b> How to run: </b>
1. Open MATLAB and set the Current Folder to this folder and make sure `PKPDProject_Task3.m` and `VEGFAbeqns.m` are in the same folder
3. Run `PKPDProject_Task3.m`

The script simulates 100 virtual patient with normally distributed variability in antibody clearance (`kcl_A` and `kcl_VA`, CV = 45%) and rest-of-body volume (`Vol_r`, CV = 30%). A lower limit of 10% of each baseline value is applied to prevent physically impossible negative values. The script generates a multi panel figure showing the concentrations of the modeled molecules in the blood, tumor, and rest-of-body compartments. The solid black lines represent median concentrations, and the shaded regions represent the 10th-90th percentile range.

<b> Saved outputs </b>
- `Q3_VirtualPatients.mat` - contains the simulated concentration data and patient-specific parameter values
- `Task3_PopPK.png` - saved figure
- `Task3_PopPK.png` - editable MATLAB figure

**<i>The saved MAT file can be loaded to reuse the simulation results without running all 100 patient simulations again, provided the scripts starts at the corresponding load option.</i>

## Task 4
