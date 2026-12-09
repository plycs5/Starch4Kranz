# -*- coding: utf-8 -*-
"""
Created on Sun May 14 17:48:20 2023
Updated on 9th December 2026

@author: simpson-c
"""

import os
import matplotlib.pyplot as plt
import pandas as pd

from Starch4Kranz import Starch4Kranz


# =============================================================================
# USER INPUTS
# =============================================================================

# Directory containing the TIFF images
image_directory = r"C:/path/to/image/directory"



# Full path and name for the results file
output_file = r"C:/path/to/output/directory/Starch4Kranz_results.csv"

# =============================================================================
# RUN STARCH4KRANZ
# =============================================================================

os.chdir(image_directory)

image_name = []
vd = []
processing = []

for filename in sorted(os.listdir(".")):
    if filename.lower().endswith(".tif"):

        vein_density, Processed, image = Starch4Kranz(
            filename=filename,
            split_mode="auto",
            trim_factor=90,
            pixel_length_um=0.7,
            x_pixels=1536,
            y_pixels=2048,
            initial_blur_factor=50
        )

        image_name.append(filename)
        vd.append(vein_density)
        processing.append(Processed)

        plt.imshow(image)
        plt.title(Processed)
        plt.pause(0.1)

plt.show()


# =============================================================================
# SAVE RESULTS
# =============================================================================

results = [["Image_Name", "VD_um_mm2", "Processing"]]
results += sorted(zip(image_name, vd, processing))

results_df = pd.DataFrame(
    results[1:],
    columns=results[0]
)

results_df.to_csv(output_file, index=False)

print("Saved results to:", os.path.abspath(output_file))
