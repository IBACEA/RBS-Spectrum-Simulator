# RBS-Spectrum-Simulator
A software that calculates an RBS energy spectrum for a two-dimensional sample.

The maximum incident ion energy is 2500 keV.

## Code description
All the Following files must be present in the same directory:

- SRBSV91.EXE       (the program to be executed)
- SRBS.DON			(a text file which describes the experiment and the sample)
- isotopes.DAT		(a file containing the natural isotops of each element)
- dEdxfp_He.DAT		(a file containing the stopping power of He in all elements)
- dEdxfp_H.DAT		(a file containing the stopping power of H in all elements)
- dEdxfp_D.DAT		(a file containing the stopping power of D in all elements)
- dEdxfp_C.DAT		(a file containing the stopping power of C in all elements)

### Input file description
#### SRBSV91 opens an input text file "SRBS.DON" which describes the experiment and the sample:

- For each line in this file, the first 33 characters are treated as comments.
- The code processes the information starting from the 34th character of each line.
- If you increase the length of the comment section, the code returns an error.
		
#### The 8 first lines describe the RBS experiment as follows:
 
    Incident particle   (He/C/D/H) : He        (ion employed in the experiment) 
    Incident ion energy      (keV) : 2000.0    (ion Energy, minimum Energy is 10 keV, maximum Energy is 2500 keV)
    Background noise coefficient   : 0.00 	   (if necessary, increasing this value introduces a background noise in the simulation)
    Horizontal detector angle(deg) : 90.0      (scattering angle, position of the detector with respect to the incident ion beam)
    Horizontal target angle  (deg) : 30.00     (angular tilt of the sample in the ion beam/detector plane)	
                                               (a positive value indicates that the sample is tilted toward the detector)
    Vertical target angle    (deg) : 10.000    (angular tilt of the sample off the ion beam/detector plane)
    Detector E resolution    (keV) : 15.00     (the energy resolution of the detector)
    Slice thickness       (micron) : 0.0002    (thickness of the slice employed to calculate the stopping power in all the layers)
  	                                           (a small value increases the calculation time)

#### Line 9 indicates the considered number of layer in the sample (the substrate is also considered as a layer)
 
    Number of layers in the sample : 3

#### Starting from line 10, there is a serie of 5 lines for each considered layers:

    Element symbols     layer    1 : Fe Ga Te   		(symbols of the elements present in the layer)
    Stoechiometry                  : 0.540 0.091 0.369  	(the stoechiometry of each element)
    Normalisation                  : 1.0    		(the sum of the stoechiometries)
    Density         (E22 mol./cm3) : 5.0  			(the density of the layer expressed in E22 mol./cm3 unit)
    Layer thickness       (micron) : 0.0508 		(the thickness of the layer expressed in micron)

### Output file description
SRBSV91 generates:

- an output text file "RRB-full-spectrum.TXT" which corresponds to the RBS simulated spectrum
- a short simulation report "RBS-report.TXT"
- subspectra of each element in the sample "RBS-LayerXX-ElemYY.TXT"

## Compilation instructions
### Platform

             Free Pascal IDE for Win32
             Target CPU: i386
             Version 1.0.12 2021/05/15
             (Compiler Version 3.2.2)

             Download: https://www.freepascal.org/download.html

### Procedure
- Please download the Free Pascal Compiler from the above link.
- Once launched the compiler, load the source file called SRBSV91.PAS.
- Clic on the 'RUN' button to compile and execute the code.

## Credits
Author:

             Denis Jalabert
             UGA, CEA, IRIG-MEM
             denis.jalabert@cea.fr
             
Modified:

             December 3, 2026
