cmake_minimum_required(VERSION 3.16.3...3.19.7 FATAL_ERROR)

project(CisternaMagnaVolumetry)

#-----------------------------------------------------------------------------
# Extension meta-information
set(EXTENSION_HOMEPAGE "https://github.com/niyaziacer/SlicerCisternaVolumetry")
set(EXTENSION_CATEGORY "Segmentation")
set(EXTENSION_CONTRIBUTORS "Niyazi")
set(EXTENSION_DESCRIPTION "Computes the volumes of five basal cisterns (magna, interpeduncularis, cruralis, ambiens, quadrigeminalis) from a SynthSeg 2.0 segmentation (SlicerSynthSeg, mri_synthseg) or VolBrain output, adds them as a segmentation to the scene and saves the results to Excel next to the T1.")
set(EXTENSION_ICONURL "https://raw.githubusercontent.com/niyaziacer/SlicerCisternaVolumetry/main/CisternaMagnaVolumetry.png")
set(EXTENSION_SCREENSHOTURLS "https://raw.githubusercontent.com/niyaziacer/SlicerCisternaVolumetry/main/Screenshots/Screenshot1.jpeg https://raw.githubusercontent.com/niyaziacer/SlicerCisternaVolumetry/main/Screenshots/Screenshot2.jpeg")
set(EXTENSION_DEPENDS "NA")

#-----------------------------------------------------------------------------
find_package(Slicer REQUIRED)
include(${Slicer_USE_FILE})

#-----------------------------------------------------------------------------
add_subdirectory(CisternaMagnaVolumetry)

#-----------------------------------------------------------------------------
include(${Slicer_EXTENSION_GENERATE_CONFIG})
include(${Slicer_EXTENSION_CPACK})
