# Multilayer-Device-1-Image-Analysis
Compares two still images of the Y-channel using MATLAB: blue inlet OPEN vs. CLOSED (two screenshots)  
open.png   -> both inlets flowing (laminar co-flow, clear divide) and  
closed.png -> blue inlet pressed shut with forceps

In each image, many cross-sections are taken across the main channel,
starting ~1 channel width past the Y-junction. Each cross-section gives:
  1) Mean intensity   = how light the channel is overall
                        (yellow = lighter, blue = darker on this camera)
  2) Split index      = mean(top half) - mean(bottom half)
                         (the "divide" between the two streams)
 Intensities are divided by plain-PDMS background in the same image, so
 differences in screen brightness / phone exposure between photos cancel.

 Statistics: Welch's two-sample t-test (open vs. closed cross-sections).
 Needs: Image Processing Toolbox + Statistics and Machine Learning Toolbox
