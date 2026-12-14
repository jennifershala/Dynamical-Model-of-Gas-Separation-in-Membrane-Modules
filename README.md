All MATLAB files with the same suffix are required to run the "main" files with the same suffix. 
I.e. project_counter needs dimensionlessTime_counter, flowCalculator_counter, model_SS_counter and model_counter to run properly.
Same is thus true for the regular co-current model and the counter-current model for multi-component feed. 
Only exception is one util for co-current, which is simply named dimensionlessTime.

The functions for dimensionlessTime and flowCalculator are in the folder utils, and the model themselves are in the folder models.

dimensionslessTime is required to convert the time interval fed to the ODE solver, based on the geometry of the system and the
number of compartments that is used. 
flowCalculator is required if one wants to analyse the behavior of the flow. Flow is not directly calculated in the models because
the ODE solvers interpret all unkown variables as state variables to be calculated. This is not true for flow, as these are 
calculated through algebraic equations. Therefore, they are calculated post ODE solver. 

If there are any other questions or problems with the code, please contact me at: 
jennish@stud.ntnu.no
