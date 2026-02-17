// TEMPLATE FOR MASKING CASPASE FLUORESCENCE OF ORGANOIDS

setMinAndMax(0, 50);

run("8-bit"); // Converts image into 8-bit gray scale

run("Enhance Local Contrast (CLAHE)", "blocksize=100 histogram=256 maximum=3 mask=*None* fast_(less_accurate)"); // Applies local contrast enhancement using CLAHE

run("Median...", "radius=5"); // Applies median filter to smooth the image

run("Auto Threshold", "method=Otsu ignore_black white"); // Sets a threshold using MaxEntropy method
setOption("BlackBackground", true); // Ensures Fiji treats the background as black, converting to a binary mask
run("Convert to Mask"); // Converts the thresholded image to a binary mask

run("Set Measurements...", "area mean standard min display redirect=None decimal=5");
run("Analyze Particles...", "size=0-0.01 circularity=0.00-1.00 show=Masks exclude"); // Analyses and measures particles (organoids)
run("Measure");
