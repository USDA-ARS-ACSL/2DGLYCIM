# GLYCIM

A mechanistic model of soybean growth, development, and yield  
Developed by the USDA‑ARS Adaptive Cropping Systems Laboratory

***

## Overview

GLYCIM is a mechanistic model of soybean growth, development, and yield.  
The photosynthesis module is written in **C++**, and the soil and plant systems are written in **Fortran**.  
The crop model is integrated with **2DSOIL**, a two‑dimensional simulator of soil water and heat movement and solute transport.  
**2DSOIL is the main driver model**, calling the crop model as a subroutine.

The repository includes three subprojects:

* **2DSOIL**
* **crop**
* **photosynthesis**

***

## Developers

### Primary Developers

* Basil Acock  — USDA-ARS primary Developers
* V. R. Reddy — USDA‑ARS
* Yakov Pachepsky - USDA-ARS
* Tony Trent - Univ of Idaho
* Dennis Timlin — USDA‑ARS
* David Fleisher — USDA‑ARS



### Additional Contributors

* Wenguang Sun — Colorado State University *(photosynthesis)*

The GLYCIM community encourages **responsible disclosure of vulnerabilities** to improve security and reliability.

***

## Branch Structure

* **dev** — holds recent code updates
* **master** — stable version  
  Changes are tested in **dev** and merged into **master** after verification.

**To collaborate:**

1. Fork the repository
2. Create a feature branch
3. Submit a pull request

***

## Building the Model

### Windows Build (Visual Studio + Intel Fortran)

GLYCIM builds successfully using:

* **Visual Studio Professional 2026**
* **Intel Fortran OneAPI‑2025.3**

Macros copy the compiled crop DLLs into the soil project's directory.  
To ensure proper library linking, the directory structure must remain:

```
2DSOIL/
crop/
photosynthesis/
```

### Linux Build (Docker)

Linux compatibility was added by **Kyungdahm Yun** (University of Washington). and modified by Dennis Timlin  
A Docker image containing compilers and makefiles for MAIZSIM is available:

👉 <https://github.com/precision-sustainable-ag/BuildMaizsim>

Instructions for 2DGLYCIM will be added in the near future
This image may be used under Linux or through **WSL2** on Windows.

***

## Running the Model

More documentation is in preparation.  
See **how to run the model** in the repository for details on:

* Preparing input files
* Running the executable
* Command‑line usage

***

## Excel Interface

An Excel‑based interface, including example input files, is available here:

👉 <https://github.com/USDA-ARS-ACSL/ExcelInterface_GLYCIM>

This interface supports the most recent GLYCIM version.

***

## Updates to 2DSOIL Since 2026

| Date          | Description                                                                                            |
| --------------| ------------------------------------------------------------------------------------------------------ |
|	12/18/2026	|	fixed index for hNew to refer to node	|
|	12/18/2026	|	date in the output file was not changing when time went to a new day. added a fix to both files	    |
|	12/16/2026	|	fixed case where runoff values were not zeroed after soil became unsaturated - had to 0 h_pond_temp	|
|	12/16/2026	|	had to remove DayofYear from declaration - it is in public	                                        |
|	12/16/2026	|	modified time loop to not execute first step made doy from dec31 made tmin max of 2C	            |
|	12/16/2026	|	updated looping for hourly and daily steps to fix error with day boundary time                   	|
|	12/16/2026	|	added a carriage return	|	|
|	12/15/2026	|	fixed   wrong order of time in call statements, removed debugging code and used dnnit for operations on time -now syn...	|
|	12/4/2026	|	fixed MW for N20	|
|	12/3/2026	|	line format changes	|
|	12/3/2026	|	removed unnessesary variables (ones that were duplicated) revised some variable names and carried out calculations fo...	|
|	12/3/2026	|	Found an instance of using JDAY instead of the correct DayofYear	|
|	12/3/2026	|	set condition for h_pond to be 0 when soil returns to unsat conditions	|
|	12/3/2026	|	zeroed out some runoff variables when boundary conditions are updated	|
|	12/3/2026	|	fixed initialization of qAct()=0  declared additional real*8 variables	|
|	12/2/2026	|	cleaning up extra variables. fixed error wher label fo Vz and Vx was reversed	|
|   12/2/2026   |  corrected G03 velocity headers to match vz,vx output order
|   12/2/2026   |   changed G05 potential soil evaporation to use varbw_air(:,2)

## updates to plant model
|	12/16/2026	|	removed comment for moisture adjustment	|
|	12/16/2026	|	fully removed use of 1.13 to adjust seed weight for moisture, this should be done in post processing	|
|	11/26/2026	|	added library export for shared variables	|
|	11/26/2026	|	changed dllexport to dllimport which is correct, however now have to modify further to be able to see the variables i...	|
|	11/17/2026	|	Update Main Stem height calculation - removing MG  criteria	|
|	11/16/2026	|	updated some comments	|
|	11/16/2026	|	changed version number	|
|	10/1/2026	|	Removed the ×1.13 factor to express SeedWT as dry mass at 0% moisture	|
|	3/23/2026	|	updated version information	|
|	2/20/2026	|	renamed a variable in crop output	|

***

## License

*CC0 1.0 Universal (Public Domain Dedication)
--------------------------------------------

To the extent possible under law, the authors have waived all copyright
and related or neighboring rights to GLYCIM. This work is published
from the United States.

You may copy, modify, distribute, and perform the work, even for
commercial purposes, all without asking permission.
For full details, see: https://creativecommons.org/publicdomain/zero/1.0/*

***

## Vulnerability Disclosure Policy
**The community is explicitly encouraged to engage in the responsible disclosure of vulnerabilities to promote collaboration and improve code security.**
If you discover a security vulnerability, please report it responsibly:
1.	**Email:** Dennis.Timlin@usda.gov with subject "Security Vulnerability - Probit Tool"
1.	**Provide details:** Description, steps to reproduce, potential impact
1.	**Confidential handling:** We will respond within 48 hours
1.	**Recognition:** Contributors acknowledged (with permission) after resolution

**Please do not publicly disclose vulnerabilities until they have been addressed.**
**Vulnerability Response Timeline**
When vulnerabilities are identified:
+	**Critical vulnerabilities:** Patched within 7 days or application taken offline
+	**High vulnerabilities:** Addressed within 14 days
+	**Medium/Low vulnerabilities:** Resolved within 30 days
+	**Users notified:** Via GitHub releases and repository notices
+	**Workarounds provided:** If immediate fixes are not possible
**If vulnerabilities cannot be timely resolved, a prominent warning will be added to this README and the application may be temporarily taken offline until fixes are implemented.**

## Contact

For questions, improvements, and collaboration, please open an issue or pull request on GitHub.

***


