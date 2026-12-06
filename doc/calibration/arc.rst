Arc
---

:Mode: Arc
:Usage: Offline, Online
:Key: MegaraArcCalibration
:Product: :class:`~megaradrp.products.wavecalibration.WavelengthCalibration`
:Recipe: :class:`~megaradrp.recipes.calibration.arc.ArcCalibrationRecipe`
:Recipe input: :class:`~megaradrp.recipes.calibration.arc.ArcCalibrationRecipeInput`
:Recipe result: :class:`~megaradrp.recipes.calibration.arc.ArcCalibrationRecipeResult`

This mode sequence includes the required actions to translate the geometrical
position of each point in the detector into physical units of wavelength. The
calibration is performed by means of using reference calibration lamps
(arc lamps) that should be part of the Instrument Calibration Module (ICM) at
F-C. Note that the optical distortions in the spectrograph will lead to
different wavelength calibrations from each individual fiber, therefore the
entire focal plane should be illuminated by the corresponding arc lamp of
choice. Given the relatively high spectral resolution and broad wavelength
coverage of MEGARA we anticipate that more than one arc lamp will be needed at
the ICM. The lamps at ICM have to deliver enough bright spectral lines for
calibrating the whole range of MEGARA spectral resolutions and wavelength
ranges (for HR modes only two VPHs shall be provided by MEGARA but more
gratings could come funded by GTC users). MEGARA has provided a whole review of
the possible illumination systems in the document TEC/MEG/151, but the
responsibility of the development of the ICM module is on the GTC side.

Requirements
++++++++++++
The entire focal plane should be illuminated with light from the ICM arc lamp
with the required  input focal ratio. This mode requires having the ICM turned
on, one of the arc lamps at the ICM also turned on, the focal-plane cover
configured (at least one of the sides should be open), the instrument shutter
open, to move the pseudo-slit to that of the instrument mode of choice, to
configure the VPH wheel mechanism in order to select the grating to be used, to
move the focusing mechanism to the position pre-defined for the specific VPH of
choice and to expose a certain time and to readout the detector a series of
exposures, being this series the arc image set.

Procedure
+++++++++
The "User" processes an observing block obtained in the observing mode Arc.
This mode includes the required actions to translate the geometrical position
of each point in the detector into physical units of wavelength. The wavelength
calibration generated is used in other stages of the data processing.

Products
++++++++

Arc image sets are to be obtained both as part of the activities related to the
verification of the instrument status and for processing data for scientific
exploitation and are part of the "Daily Calibration Modes".

A data structure containing information about wavelength calibrations
(the format is TBD), a QA flag, a text log file of the processing and a
structured text file containing information about the processing.

Halo of the bright lines
++++++++++++++++++++++++

In cold nights some VPHs spread 8-14 % of the light of every point of the
detector into a faint ring around it, with a radius proportional to the
wavelength (about 7.3 pixels per 1000 Angstrom): the low-surface-brightness
wings of the bright lines. The recipe measures the amplitude of this halo in the
isolated bright lines of the arc, after subtracting the normal wings of the
lines (a level per VPH, measured in the arcs of summer nights), and stores it
in the field ``halo`` of ``master_wlcalib``: ``amplitude``, the fraction of the
flux in the halo at the centre of the slit, ``nlines``, and the amplitude along
the slit, ``profile``, at the image rows ``rows`` (bands of 40 fibers every 50;
it changes by 20-50 % along the slit and from night to night). It is measured
only in the red VPHs (HR-I, HR-R, LR-I, LR-R, LR-Z, MR-R, MR-RI): in the blue
ones the lines are too crowded. The recipes that extract fibers (fiber flat,
twilight flat, standard stars and science images) remove the halo from the 2D
image before the extraction with ``halo_correction: true``, using the profile
(or the amplitude at the centre, for calibrations without it); the corrected
image gets the keyword ``HALOAMP``. See :mod:`megaradrp.processing.halo`.

Width of the lines
++++++++++++++++++

The result ``fwhm_image`` describes the FWHM of the arc lines, along the
spectral direction, over the detector. The FWHM is measured with a Gaussian fit
plus a constant background in one of every three fibers, only in bright lines
that are isolated (no other peak above 3 % of the line within 10 pixels) and
not saturated in the reduced image. A 2D Legendre polynomial of degree 6 in the
column and 4 in the fiber, fitted with sigma clipping, describes the FWHM; in
the archive arcs it follows the lines with a scatter of about 3 % of the FWHM.

``fwhm_image`` has the model evaluated in each pixel of the detector, in
pixels, with the fiber of the pixel interpolated between the traces. Out of
the columns and fibers of the lines, the model takes the value of the border,
and it is limited to the range of FWHM of the lines. The header has the model
(keywords ``FWDEG1``, ``FWDEG2``, ``FWCi_j``, ...), the number of lines
(``FWNLINES``, ``FWNUSED``), their median FWHM (``FWMEDIAN``) and the rms of
the residuals (``FWRMS``). The extension ``LINES`` has the lines measured:
fiber, pixel of the RSS, column of the detector, wavelength, FWHM in pixels and
in wavelength, peak and whether the line is used in the model. See
:mod:`megaradrp.processing.linewidth`.

The width of the lines is compared with a reference for the instrument mode,
VPH and lamp: a model of the same kind fitted to the lines of good arcs of the
public archive, distributed with megaradrp (``line_width_reference.json``). The
index of the width is the median of the ratio of the FWHM of the lines to the
reference, in all the detector, in the centre (the middle third of the columns
and of the fibers) and in the corners (the columns and fibers out of their
middle third). In the good arcs of the archive the index has a scatter of 1-3
%. A defocus of the spectrograph makes the lines wider in the centre or in the
corners, depending on its sign.

The index is stored in the field ``line_width`` of ``master_wlcalib``
(``reference``, ``total``, ``centre``, ``corners`` and the number of lines in
each zone) and in the header of ``fwhm_image`` (``FWREF``, ``FWINDEX``,
``FWINDCEN``, ``FWINDCOR``). If the index is over 1.07 in any zone, the recipe
warns that the lines are wider than the reference and suggests checking the
focus of the spectrograph; if the total index is under 0.94, it warns that the
reference may not apply. The index does not change the QC of the calibration.
Without the lamp in the tags of the observation, or without a reference for
the VPH and lamp, the index is not computed.

Recipe, inputs and results
++++++++++++++++++++++++++

.. autoclass:: megaradrp.recipes.calibration.arc.ArcCalibrationRecipe
      :members:
