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
not saturated in the reduced image (see
:mod:`megaradrp.processing.saturation`). A 2D Legendre polynomial of degree 6 in the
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

Wavelength reference and broad lines
++++++++++++++++++++++++++++++++++++

The wavelengths of the calibration refer to the *peak* of the arc lines: each
line is located at the vertex of a parabola fitted to the logarithm of the 5
pixels around its maximum. Unresolved lines measured by their peak, or with a
Gaussian fit, fall at their wavelength: the arc lines themselves and the sky
lines (less than 0.6 km/s of error).

The line spread function (LSF) of MEGARA is asymmetric: it has a ramp and a
long wing towards the centre of the detector, so its centroid is not at its
peak. The observed profile of a line is its intrinsic profile convolved with
the LSF; the convolution adds the centroids but does not keep the peak, so a
line broader than the LSF moves towards the centroid of the LSF, whatever the
way it is measured. A line much broader than the LSF, or any line measured
by its centroid (moments, cross-correlation, a fit with a Gaussian LSF),
appears shifted by the offset between the centroid and the peak of the LSF,
:math:`\Delta c`; a line of intrinsic width :math:`\sigma` by a fraction
:math:`g(\sigma)\,\Delta c`, from 0 for an unresolved line to 1 for a very
broad one. In the public archive (2018-2024) the offset is

* LR-R, LR-I and LR-Z: +10 to +24 km/s at the bluest lines (largest in the
  centre and the lower end of the slit), decreasing to -4 to -8 km/s at the
  red end;
* LR-B and the MR VPHs: +2 to +8 km/s in the blue, -2 to -7 km/s in the red;
* HR-R and HR-I: within +-2 km/s, down to -6 km/s at the reddest lines of
  HR-I.

It changes from night to night by 1-3 km/s at the blue end of the LR VPHs
(mainly with the focus of the spectrograph), and it is stable within a night.
The fraction :math:`g(\sigma)`, from a model of the LSF fitted to the arc
lines (approximate, the intrinsic profile being a Gaussian of width
:math:`\sigma` in pixels of the extracted spectra):

.. list-table::
   :header-rows: 1

   * - :math:`\sigma`
     - LR, Gaussian fit
     - LR, peak (5 px)
     - HR, Gaussian fit
     - HR, peak (5 px)
   * - 0 px
     - 0
     - 0
     - 0
     - 0
   * - 1 px
     - 0.15
     - 0.05
     - 0.30
     - 0.10
   * - 2 px
     - 0.47
     - 0.26
     - 0.62
     - 0.38
   * - 4 px
     - 0.79
     - 0.63
     - 0.87
     - 0.75
   * - very broad
     - 1
     - 1
     - 1
     - 1

One pixel is about 14 km/s in the LR VPHs, 7 km/s in the MR VPHs and 4.5 km/s
in the HR VPHs; the MR VPHs, not modelled, are expected between LR and HR.

The recipe measures :math:`\Delta c` in the isolated bright lines of each arc,
without a model of the LSF: the first moment of the line over +-12 pixels,
with the background at 21-26 pixels, minus the peak of the calibration. The
median per line and band of fibers (12 bands) is stored in the field
``peak_centroid`` of ``master_wlcalib``, in km/s, positive redward:
``wavelengths`` of the lines, ``fibers`` of each band and ``dc_kms``. The
solution does not change. The fields ``halo``, ``line_width`` and
``peak_centroid`` are described in the schema of the structured calibrations
(``basestruct.json`` in :mod:`megaradrp.schemas`), with which
``master_wlcalib`` is validated; the sizes of ``dc_kms`` are checked by
:class:`megaradrp.validators.WaveCalibChecker`. The isolated lines are few, 2 to 20 per VPH, so
between them the offset is interpolated linearly, and out of their range the
value of the first or last line is used;
:func:`megaradrp.processing.peakcentroid.broad_line_shift` gives the shift in
wavelength at any wavelength and fiber::

    from megaradrp.processing.peakcentroid import broad_line_shift

    # shift of a very broad line, Angstrom
    shift = broad_line_shift(master_wlcalib, 6563.0, fiber=312)
    # a line of intrinsic sigma of 2 pixels, fitted with a Gaussian in LR
    shift = broad_line_shift(master_wlcalib, 6563.0, fiber=312, fraction=0.47)

Recipe, inputs and results
++++++++++++++++++++++++++

.. autoclass:: megaradrp.recipes.calibration.arc.ArcCalibrationRecipe
      :members:
