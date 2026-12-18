# obsview_python

A modular pipeline for reading data assimilation diagnostic files and producing
various plots for monitoring purposes. This product is designed to help the GMAO 
transition from GSI to JEDI by being able to handle both ODS(GSI) and IODA(JEDI) 
diagnostic files. 

## Getting started

### Installation
A copy of the package can be downloaded using

```csh
git clone -b feature/lyubo-t/python https://github.com/GEOS-ESM/Obsview.git
```

### Dependencies
This package currently requires the installation of several python libraries. 
For **discover** users, the necessary libraries can be installed by sourcing 
g5_modules:

```csh
source ~dao_ops/GEOSadas-5_43_0/GEOSadas/install-SLES15/bin/g5_modules
```
Then set the correct python path(to allow for correct imports):

```csh
setenv PYTHONPATH /path/to/Obsview
```

*Side note:*
There are future plans on managing package dependencies using **uv** but this
feature is not available at this time.

### Usage
Once the package and dependencies have been installed, navigate to the directory 
containing run.py:

```csh
cd Obsview/python/obsview_python/
```

The program can be ran using:

```csh
python3 run.py
```

Additionally, if the user wants to specify their own config and reference files,
they can use:

```csh
python3 run.py -c `<path/to/config>` -r `<path/to/reference>`
```

## User interface

### Configuration yaml

Level selection: Hyphen will loop through individual levels inside range, not 
generate stats for all levels inside range. 

### Reference yaml

## Contributing
This package is still in its development stage so the authors ask that there are
no pull requests at this time. Instead, if there are any issues or suggestions, 
inquiries can be emailed to [this email](mailto:ltrayano@ndc.nasa.gov)

## Latest changes

- Fixed errors associated with generating level labels inside plot filenames. 
  Level labels are now true level numbers instead of arbitrary indices

- Added more robust save directories and ability to select multiple channels for 
  respective plots(i.e. time series and spatial coverage)

