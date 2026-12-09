# Starch4Kranz

MATLAB and Python scripts for extracting vein-density measurements from starch-stained leaf samples. Python version has been updated to v2; MATLAB version has not.

## Python

### Requirements

The Python implementation uses:

- OpenCV (`cv2`)
- NumPy
- Matplotlib
- scikit-image
- SciPy
- PlantCV
- pandas
- statistics (included in the Python standard library)

The updated version has been tested with Python 3.13.

A Conda environment can be created with:

```bash
conda create -n starch4kranz -c conda-forge python=3.13 plantcv opencv numpy scipy scikit-image matplotlib pandas
conda activate starch4kranz
```

## MATLAB

Ensure the MATLAB function files are either:

- In the same directory as the images being analysed, or
- Added to the MATLAB path.

### `Starch4Kranz.m`

Main MATLAB function.

### `running_Starch4Kranz.m`

Example script containing the settings required to run `Starch4Kranz.m`.

### `blur.m`

Blurs a grayscale image. This code was copied from:

[MATLAB Central: Write a function called blur that blurs the input image](https://uk.mathworks.com/matlabcentral/answers/472573-write-a-function-called-blur-that-blurs-the-input-image?s_tid=mwa_osa_a)

