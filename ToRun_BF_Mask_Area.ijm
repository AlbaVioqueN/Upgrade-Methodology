// TEMPLATE FOR MASKING ORGANOIDS AND MEASURING AREA COVERAGE OF MASK

run("8-bit"); // Converts image into 8-bit gray scale

run("Enhance Local Contrast (CLAHE)", "blocksize=100 histogram=256 maximum=3 mask=*None* fast_(less_accurate)"); // Applies local contrast enhancement using CLAHE

run("Invert"); // Inverts greyscale image

run("Subtract Background...", "rolling=100"); //Removes uneven ilumination

run("Median...", "radius=5"); // Applies median filter to smooth the image

setAutoThreshold("MaxEntropy dark no-reset"); // Sets a threshold using MaxEntropy method
setOption("BlackBackground", true); // Ensures Fiji treats the background as black, converting to a binary mask
run("Convert to Mask"); // Converts the thresholded image to a binary mask

run("Fill Holes"); 

run("Set Measurements...", "area mean standard min display redirect=None decimal=5");
run("Analyze Particles...", "size=0.000001-0.01 circularity=0.00-1.00 show=Masks exclude"); // Analyses and measures particles (organoids)
run("Measure");

