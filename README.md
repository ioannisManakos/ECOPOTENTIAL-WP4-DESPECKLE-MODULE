# ECOPOTENTIAL: optical-guided radar despeckling

Radar images often look grainy, even over a uniform surface. This ECOPOTENTIAL research module uses a three-band optical image of the same area to guide the smoothing of a radar image. It was developed by Georgios Kordelas and Ioannis Manakos (CERTH).

## Inputs and output

| Argument | What to supply |
| --- | --- |
| `-i` | Input radar raster. The script reads its first band. |
| `-g` | Three-band optical image (RGB). Align it to the radar image first: both must cover the same pixels on the same grid. |
| `-m` | Optional cloud mask on that grid: 0 for clear, 1 for cloud. |
| `-o` | A new output path for the filtered radar image (single-band Float32 GeoTIFF). |

See the [Python script](Guided_filter_despeckling.py) and the [original illustrated instructions (Word)](Instructions_how_to_run_descpeckling_script_python.docx). The instructions describe a Windows/Python 2.7 setup using GDAL, NumPy and OpenCV. The radar and optical example files named in the instructions are not included here.
