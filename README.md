# Comparing-PopPK-PopPD-of-Bevacizumab
## Task 1

## Task 2

## Task 3 - Population Pharmacokinetics (PopPK)
<b>Main script:</b> `Group19_PKPDProject_Task3.m`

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
<b>Main script:</b> `Group19_PKPDProject_Task4.m`

<b> Required files: </b>
- `VEGFAbeqns.m` - MATLAB function containing the model equations.
- `VirtualPatientsTask4_corr.csv` - corrected csv from the instructor containing the tumor VEGF and VEGFR2 production rates (pM/min) for the 100 patients.

<b> How to run: </b>
1. Open MATLAB and set the Current Folder to this folder and make sure `Group19_PKPDProject_Task4.m`, `VEGFAbeqns.m` and `VirtualPatientsTask4_corr.csv` are in the same folder
2. Run `Group19_PKPDProject_Task4.m`

The script simulates 100 patients, each with its own tumor VEGF and VEGFR2 production rates taken from `VirtualPatientsTask4_corr.csv`; all other parameters keep their baseline values. Each patient is first run to its own pre-treatment steady state, then given the 10 mg/kg antibody dose and simulated for 21 days. The script generates a multi panel figure showing the concentrations of the modeled molecules, including the VEGF-VEGFR2 complex, in the blood, tumor, and rest-of-body compartments. The solid black lines represent median concentrations, and the shaded regions represent the 10th-90th percentile range. Free VEGF in the tumor is plotted on a log axis.

<b> Saved outputs </b>
- `Q4_VirtualPatients.mat` - contains the simulated concentration data and patient-specific production rates
- `Task4_PopPD.png` - saved figure

**<i>Set `runSimulation = false` at the top of the script to load `Q4_VirtualPatients.mat` instead of running all 100 patient simulations again.</i>**
