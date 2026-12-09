# Library of serial robots

This repository contains a collection of models of serial robots. The models comprise symbolically generated kinematics and dynamics of the robots. In addition, parameter sets of existing robots are available.

Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2018-08  
(C) Institute of Mechatronic Systems, University of Hannover

## Usage

To use this repository, the path has to be initialized with the script `serroblib_path_init.m` from the root folder.

### Dependencies

The robot models require the following toolboxes, which also have to be downloaded and have their path initialized in Matlab (in this order):
* matlab_toolbox: [GitHub](https://github.com/SchapplM/matlab_toolbox), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/matlab-toolbox)
* robotics-dep-ext: [GitHub](https://github.com/SchapplM/robotics-dep-ext), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/matlab-ext)
* robotics-toolbox: [GitHub](https://github.com/SchapplM/robotics-toolbox), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/matlab-robotik-toolbox)
* robsynth-modelgen: [GitHub](https://github.com/SchapplM/robsynth-modelgen), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/hybriddyn)
  * Always needed, because some template functions are copied from it. Maple itself is only needed to generate code for new robot models; the functions of the existing models are included in this repository.
  * The environment variable `MAPLE_BIN` has to point to the current Maple installation (see README). On Windows, this has to be done through the file MAPLE_BIN.env (see README)

## Contents

The robot models are sorted by the number of joint DoF of the robots and listed in csv tables.
There are functions for adding, reading and filtering robot models.

The following terms are distinguished:

* Type: characterized by the number and kind of joints, e.g. `S4RRPR` (S=serial, 4=4 DoF, RRPR=order of the joints)
* Model: exact arrangement of the joints (perpendicular, parallel, offset, in one point), e.g. `S4RRPR1` as one possibility of arranging the joints R,R,P,R in this order.
* Variant/model variant: more specific choice of the parameters of a model, e.g. setting a previously free length parameter to zero, or an angle parameter to 0 or Pi/2. Denoted by `S4RRPR1V1`
* Robot: parameterized robot model, e.g. "Kuka KR 5 scara R350 Z320" for a Kuka robot with kinematics of type RRPR1

### Example

Load an industrial robot with its parameters and compute its forward kinematics:

```matlab
RS = serroblib_create_robot_class('S6RRRRRR10V2', 'S6RRRRRR10V2_KUKA1');
RS.fkineEE(zeros(6,1)) % pose of the end effector
```

The first argument is the model or model variant, the second one a robot from the file `models.csv` of this model. The result is an instance of the class `SerRob` of the robotics toolbox.

### Functions

The exact arguments and the way the functions work can be taken from their source code and from example calls.

Building the database (e.g. with results of the structural synthesis):
* `serroblib_add_robot`: add a new robot to the database. The robot is described with modified DH parameters according to [KhalilKle1986].

Sorting the database:
* `serroblib_gen_bitarrays`: save the robot models from the csv tables efficiently as bit arrays in Matlab data files. Has to be done before the database is read.
* `serroblib_create_robot_csv_all`: script for writing csv tables that describe the individual robots of the models.
* `serroblib_remove_robot`: remove a robot model from the database.

Reading and using the database:
* `serroblib_filter_robots`: output a list of robots by filter criteria (such as number and kind of DoF)
* `serroblib_find_robot`: find a robot model in the csv tables
* `serroblib_create_robot_class`: create an instance of a Matlab class for a robot, which then allows further computations with the robot model
* `serroblib_generate_mapleinput`: create the input data for the code generation of this robot
* `serroblib_generate_code`: compute kinematics and dynamics functions symbolically with the Maple toolbox.
* `serroblib_create_template_functions`: generate the template functions of the Maple toolbox.
* `serroblib_update_template_functions`: update the template functions to the newest version
* `serroblib_addtopath`, `serroblib_removefrompath`: add the Matlab functions of this robot to the Matlab path so that the function calls work, or remove them.
* `serroblib_compile_functions`: compile the Matlab functions of the robot models as mex files
* `serroblib_format_robot_name`: format the name of a robot for publications (Latex)
* `scripts/generate_variant_pkin_conv_fcns`: generate functions for converting the kinematics parameters between variants and their corresponding general models

Determining and adding further properties of the robot (necessary because some properties can only be computed with the generated Matlab functions): 
* `scripts/correct_phi_N_E.m`
* `scripts/determine_jointnumber_influence_ee_position.m`
* `scripts/determine_ee_dof.m`
* `scripts/write_structsynth_origin.m`
* `scripts/determine_multi_dof_joints.m`

Checking the database:
* `scripts/check_model_enumeration.m` checks whether the numbering has gaps after kinematics have been deleted.
* `scripts/check_structsynth_origin.m` checks whether at least one origin is given for each model in the database (created manually, or automatic structural synthesis with certain settings).

Modifying the database: if the format of the database is changed later, this is done automatically by scripts (folder `scripts`). The following scripts can serve as examples for further modifications:
* `add_csv_column_ee_phi.m` and `correct_phi_N_E.m`: add and fill columns for the additional EE rotation
* `add_csv_column_pos_infl_joint.m` and `determine_jointnumber_influence_ee_position.m`: additional column for the number of the last joint that affects the EE position.
* `add_csv_column_structsynth_origin.m`: additional columns for the origin of the model
* `add_csv_column_multidofjoint.m`: additional columns for marking multi-DoF joints

### Adding a robot by hand

For a chain that does not come from the structural synthesis, in this order:

1. `serroblib_add_robot`, then `serroblib_gen_bitarrays`.
2. `serroblib_generate_mapleinput` and `serroblib_generate_code`.
3. The scripts listed above, in the order `correct_phi_N_E`, `determine_ee_dof`, `determine_jointnumber_influence_ee_position`, `determine_multi_dof_joints`, `write_structsynth_origin`. They fill the columns that `serroblib_add_robot` leaves at `?`.
4. Set the origin column "Manuell" (manual) to 1 by hand, then run `serroblib_gen_bitarrays` again.

### Overview files

All information of the robot library is stored in csv files (separator: semicolon). This allows automatic processing and version control.

#### List of robot models for one joint sequence (SxRPR..R.csv)

The file `mdl_xdof/SxRRRRRR.csv` contains the MDH parameters of all robot models and model variants with the corresponding joint sequence. Here,

* S denotes serial robots,
* x is the number of joint DoF,
* R/P denotes a revolute or prismatic joint.

The table contains the MDH parameters in symbolic form and shows the kinematic structure through the 0 and 90° entries in the parameters. Model variants are marked by a V appended to the model name. In the table, however, they are always directly below the general models.

The tables are created automatically by `serroblib_add_robot.m`. They have the following columns:

* Name
* Joint 1: column spanning several sub-columns with the kinematics parameters of the joint (MDH)
* ...
* Joint N: for each joint there is one large column with sub-columns
* EE transformation (phi_N_E): constant rotation (in XYZ Euler angles) from the last body frame of the robot according to the MDH notation to the end effector. This rotation is set such that
  * the EE frame and the base frame coincide (for 2T1R and 3T1R)
  * the z-axis of the EE is only affected indirectly (for 3T2R)
* EE DoF (base frame): degrees of freedom of the end effector, given as 
  * velocity (first three columns) and 
  * angular velocity (columns 4 to 6) in the base frame, and as 
  * time derivative of the Euler angles (columns 7 to 9), i.e. of the XYZ Euler angles of the rotation matrix from the end-effector frame to the base frame.

  The first six entries correspond to the usual twist notation in screw theory and in [Ramirez2018].
* Further properties: contains properties useful for the computations, such as 
  * the number of the last joint that affects the EE position, or 
  * possible equivalent representations with multi-DoF joints (spherical, universal joint).
* Origin of the kinematic chain: contains a "1" if the kinematic chain results from the respective structural synthesis. This shows directly whether a kinematic chain 
  * was created manually (column 1)
  * results from the structural synthesis of serial robots (column 2)
  * or was generated as a leg chain of a PKM (columns 3 and 4). Leg chains for PKM, e.g. with 3T0R DoF, typically have more joints and DoF than the platform.
  * If a model variant was created by combining revolute joints into spherical joints, this is entered in column 5.

#### List of robot parameters for one robot model (models.csv)

The file `mdl_xdof/SxRRRRRRyyyyy/models.csv` contains possible robot parameters for the corresponding robot model. Here,

* the model is denoted as above,
* y is the running number of the robot model.

The table contains numerical values of the individual MDH parameters.

#### Matlab file with model overview

The csv files contain all information of the robot library. The data is additionally stored in compressed form: `mdl_xdof/Sx_list.mat` contains the same data as the csv tables for easier processing in Matlab.

#### Folder with results of the structural synthesis

The folder `synthesis_result_lists` contains all results of the structural synthesis of serial chains as text files. The results of a structural synthesis with certain settings are each stored in a separate file. The script `write_structsynth_origin.m` uses these files to enter the origin of the models in the database.

### Kinematics and dynamics functions

#### Folder "hd"

The kinematics and dynamics models, which are the core of this collection, are stored as Matlab functions in the respective model folders `mdl_xdof/SxRRRRRRyyyyy` in the subfolder `hd`.
The meaning of the function names is explained in the README of the Maple toolbox. Abbreviations are used for the kind of function, the kind of derivation and the parameters used.
The folder `hd` only contains function files with symbolic computations specific to the system.

#### Folder "tpl"

Some functions are generated from template files and stored in the folder `tpl` (short for "templates").
This structure allows regenerating the template functions without storing a new version in Git.
The template functions are necessary for compiling the functions as mex files.

#### User-specific template functions

The template functions are stored in the folder `template_functions`.
User-specific functions can also be added here, which are then created for the respective robot.
This makes it possible to create compilable functions for all robots in the model database. Template functions must have the prefix "robot_" and the ending ".m.template".
Information on the substitution expressions can be found in the existing templates from the repository of the Maple toolbox (folder `robot_codegen_scripts/templates_num`) and in the list `codeexport/SxRRPRy/matlabfcn/SxRRPRy_matlab_code_substitution_expressions.md` created for each robot.


#### Simulink models

In addition, Simulink libraries are stored in the folder `hd` (mdl format, starting with the prefix "lib"). The Simulink libraries can be used for simulations or directly for controllers on real-time systems.

### CAD models

CAD models can also be stored in the database for the parameterized robot models. They can then be used for visualization with the Matlab class `SerRob`.
The CAD models are stored in the subfolder `CAD_robotname` of `mdl_xdof/typename`.  
Each CAD folder contains the CAD models of the individual robot bodies in STL format (binary, not ASCII) and an initialization file `robotname_init_CAD.m`. It defines, e.g., the coordinate transformations between the body frames and the origin and orientation in the STL files.  
Since only the file `robotname_init_CAD.m` is essential, the CAD models are not checked in to the original repository (so that the repository does not become too large and no license problems occur).

### Tests

The folder `examples_tests` contains test scripts with which the functions of this library can be run.

Further examples are in the robotics repository for the robot class `SerRob`, using the models of this toolbox.

## References

* [Schappler2025_Diss] Schappler, M.: Combined Structural and Dimensional Synthesis of Task-Specific Parallel-Robot Manipulators: Functional Redundancy and Design Optimization, Dr.-Ing. thesis, Leibniz Universität Hannover (2025), [doi:10.15488/19028](https://doi.org/10.15488/19028)
  * Database of serial chains and their use as leg chains of parallel robots, Sect. 3.2.1 and 3.3.1
* [Ramirez2018] Ramirez, D.: Automatic Generation of Task-specific Serial Mechanisms using Combined Structural and Dimensional Synthesis, dissertation, Leibniz Universität Hannover (2018), [doi:10.15488/4571](https://doi.org/10.15488/4571)
  * Structural synthesis of serial chains
* [KhalilKle1986] Khalil, W., Kleinfinger, J.-F.: A new geometric notation for open and closed-loop robots, IEEE International Conference on Robotics and Automation (1986), [doi:10.1109/robot.1986.1087552](https://doi.org/10.1109/robot.1986.1087552) <a name="KhalilKle1986"></a> 
  * Notation of the MDH parameters
