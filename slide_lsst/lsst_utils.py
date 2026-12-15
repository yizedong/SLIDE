from lsst.daf.butler import Butler, Timespan
from lsst.rsp import get_tap_service
import lsst.geom
import lsst.afw.display as afwDisplay
from astropy.time import Time
import numpy as np
import lsst.geom as geom
from astroquery.gaia import Gaia
from astropy.coordinates import SkyCoord
from astropy.wcs.utils import skycoord_to_pixel, pixel_to_skycoord
from astropy.nddata import CCDData
from astropy.io import fits
from astropy.wcs import WCS
from photutils.aperture import SkyCircularAnnulus, SkyCircularAperture, ApertureStats
from photutils.background import Background2D
from photutils.psf import ImagePSF
from astropy.table import QTable
from photutils.psf import IterativePSFPhotometry
from photutils.background import LocalBackground, MMMBackground
from photutils.detection import DAOStarFinder
from photutils.psf import PSFPhotometry
from astropy.nddata import Cutout2D
from astropy.wcs.utils import fit_wcs_from_points


import logging
logger = logging.getLogger(__name__)

DEFAULT_MASK_PLANES = ["BAD", "SAT", "INTRP", "CR", "EDGE", "SUSPECT", "NO_DATA",
                       "SENSOR_EDGE", "CLIPPED", "CROSSTALK", "UNMASKEDNAN", "STREAK"]


def as_legacy_exposure(image):
    """Return an lsst.afw Exposure for ``image``.

    From DP2 (Science Pipelines v30) the butler serves ``visit_image`` and
    ``deep_coadd`` as ``lsst.images`` objects (e.g. ``VisitImage``), which lack
    the afw API SLIDE uses (``.filter``, ``getInfo()``, ``getPsf()``...). Those
    objects provide ``to_legacy()``; afw Exposures are returned unchanged.
    """
    if not hasattr(image, "getInfo") and hasattr(image, "to_legacy"):
        return image.to_legacy()
    return image


def available_mask_planes(visit_image, mask_type):
    """Drop requested mask planes that this image's mask does not define.

    DP2 masks have no SENSOR_EDGE or CLIPPED plane, and asking afw for an
    unknown plane raises InvalidParameterError.
    """
    have = visit_image.mask.getMaskPlaneDict()
    missing = [m for m in mask_type if m not in have]
    if missing:
        logger.debug(f"mask planes not present in this image, ignored: {missing}")
    return [m for m in mask_type if m in have]

def query_lsst_visits(butler, ra, dec, band, time1=None, time2=None, image_type='visit'):
    """
    Query LSST Butler for visit or coadd images within a sky region.
    
    Parameters
    ----------
    butler : lsst.daf.butler.Butler
        Butler instance for data access
    ra : float
        Right ascension in degrees
    dec : float
        Declination in degrees
    band : str
        Filter band name
    time1 : astropy.time.Time
        Start time
    time2 : astropy.time.Time
        End time
    image_type : str
        Image type: 'visit' or 'coadd'
        
    Returns
    -------
    list
        Dataset references matching the criteria
    """
    #butler = Butler("dp1", collections="LSSTComCam/DP1")

    if image_type == 'visit':
        time1 = Time(time1, format="isot", scale="tai")
        time2 = Time(time2, format="isot", scale="tai")
        timespan = Timespan(time1, time2)
        
        dataset_refs = butler.query_datasets("visit_image",
                                             where="band.name = :band AND \
                                             visit.timespan OVERLAPS :timespan AND \
                                             visit_detector_region.region OVERLAPS POINT(:ra, :dec)",
                                             bind={"band": band, "timespan": timespan,
                                                   "ra": ra, "dec": dec},
                                             order_by=["visit.timespan.begin"])

    elif image_type == 'coadd':
        dataset_refs = butler.query_datasets("deep_coadd",
                                             where="band.name = :band AND \
                                             patch.region OVERLAPS POINT(:ra, :dec)",
                                             bind={"band": band,
                                                   "ra": ra, "dec": dec},
                                             order_by=["tract", "patch"])

    else:
        raise ValueError("image_type must be 'visit' or 'coadd'")

    return dataset_refs

def lsst_bad_mask(visit_image, mask_type = None):
    visit_image = as_legacy_exposure(visit_image)
    mask = visit_image.mask.array
    if not mask_type or mask_type == ['']:
        bitmask = visit_image.mask.getPlaneBitMask(available_mask_planes(visit_image, [
                "BAD",          # detector bad pixel
                "SAT",          # saturated pixel
                "INTRP",        # interpolated pixel
                "CR",           # cosmic ray
                "EDGE",         # edge of the detector
                #"DETECTED",     # source detected
                #"DETECTED_NEGATIVE",  # negative source detected
                "SUSPECT",      # suspicious pixel
                "NO_DATA",      # no data available
                "SENSOR_EDGE",  # sensor edge
                "CLIPPED",      # pixel in clipped area
                "CROSSTALK",    # crosstalk
                #"NOT_DEBLENDED",# not deblended
                "UNMASKEDNAN",  # unmasked NaN
                #"VIGNETTED",    # vignetting
                "STREAK",       # streak from satellite or airplane
            ]))
    else:
        bitmask = visit_image.mask.getPlaneBitMask(available_mask_planes(visit_image, mask_type))
    image_mask = (visit_image.mask.array & bitmask) != 0
    return image_mask

def lsst_visit_to_ccddata(visit_image, mask_type = ["BAD", "SAT", "INTRP", "CR", "EDGE", "SUSPECT", "NO_DATA", "SENSOR_EDGE", "CLIPPED", "CROSSTALK", "UNMASKEDNAN", "STREAK"], saveas=None):
    data = visit_image.image.array
    #header = fits.Header(visit_image.getWcs().getFitsMetadata().toDict())
    #wcs = WCS(header)
    wcs = lsst_refine_wcs_astropy(visit_image, n_points=10)
    mask = lsst_bad_mask(visit_image, mask_type=mask_type)
    
    sat_mask = lsst_bad_mask(visit_image, mask_type = ['SAT'])
    masked_values = data[sat_mask] 
    finite_values = masked_values[np.isfinite(masked_values)]
    SATURATE = np.nanmax(finite_values) if finite_values.size > 0 else 60000
    
    ccddata = CCDData(data, wcs=wcs, unit='adu')
    ccddata.mask = mask
    ccddata.meta['SATURATE'] = SATURATE
    ccddata.meta['sci_zp'] = 2.5 * np.log10(3631e9)
    if saveas is not None:
        visit_image.writeFits(saveas)
    return ccddata

def get_visit_fwhm(visit_image, ra, dec):
    SIGMA_TO_FWHM = 2.0*np.sqrt(2.0*np.log(2.0))
    x, y = lsst_world_to_pixel(ra, dec, visit_image)
    
    info_calexp = visit_image.getInfo()
    psf_calexp = info_calexp.getPsf()
    
    point_image = lsst.geom.Point2D(x, y)
    psf_shape = psf_calexp.computeShape(point_image)
    psf_sigma = psf_shape.getDeterminantRadius()
    psf_fwhm = psf_sigma * SIGMA_TO_FWHM
    return psf_fwhm

def lsst_visit_to_psf(visit_image, ra, dec):
    x, y = lsst_world_to_pixel(ra, dec, visit_image)
    psf = visit_image.getPsf()
    xy = lsst.geom.Point2D(x, y)
    psf_image = psf.computeImage(xy)
    ccddata = CCDData(psf_image.array, unit='adu')
    return ccddata


def lsst_visit_to_psf_median(visit_image, ra, dec, cutout=True, cutout_size=4000, sample_number=20):
    if not cutout:
        cutout_size = (4000, 4000)
    if isinstance(cutout_size, (int, float)):
        cutout_size = (int(cutout_size), int(cutout_size))
    else:
        cutout_size = (int(cutout_size[0]), int(cutout_size[1]))
    
        

    data = visit_image.image.array
    ny, nx = data.shape

    # Get WCS and center in pixel coordinates
    #header = fits.Header(visit_image.getWcs().getFitsMetadata().toDict())
    #wcs = WCS(header)
    #xcen, ycen = astropy_world_to_pixel(ra, dec, wcs)
    xcen, ycen = lsst_world_to_pixel(ra, dec, visit_image)

    # Shift center inward if too close to edge
    #half_x, half_y = cutout_size[0] // 2, cutout_size[1] // 2
    #xcen = np.clip(xcen, half_x, nx - half_x)
    #ycen = np.clip(ycen, half_y, ny - half_y)

    # Sample PSFs
    psf = visit_image.getPsf()
    psf_stars = []

    for dx in np.linspace(-cutout_size[0] / 2 + 13, cutout_size[0] / 2 - 13, sample_number):
        for dy in np.linspace(-cutout_size[1] / 2 + 13, cutout_size[1] / 2 - 13, sample_number):
            x_sample, y_sample = xcen + dx, ycen + dy
            xy = lsst.geom.Point2D(x_sample, y_sample)
            try:
                psf_image = psf.computeImage(xy).getArray()
            except Exception:
                continue
            psf_stars.append(psf_image)

    if len(psf_stars) == 0:
        raise RuntimeError("No valid PSFs found in the region.")

    shapes = [s.shape for s in psf_stars]
    modal_shape = max(set(shapes), key=shapes.count)
    psf_stars = [s for s in psf_stars if s.shape == modal_shape]
    # Stack and normalize
    stacked = np.median(np.stack(psf_stars, axis=0), axis=0)
    psf_final = stacked / np.sum(stacked)

    ccddata = CCDData(psf_final, unit='')

    return ccddata
        


def lsst_world_to_pixel(ra, dec, visit_image):
    wcs = visit_image.wcs
    if isinstance(ra, (int, float)):
        spherePoint = lsst.geom.SpherePoint(ra*geom.degrees, dec*geom.degrees)
        pixel_coord = wcs.skyToPixel(spherePoint)
        x = pixel_coord.getX()
        y = pixel_coord.getY()
    else:
        sphere_points = [geom.SpherePoint(_ra, _dec, geom.degrees) for _ra, _dec in zip(ra, dec)]
        pixel_coords = [wcs.skyToPixel(sp) for sp in sphere_points]
        x = [pt.getX() for pt in pixel_coords]
        y = [pt.getY() for pt in pixel_coords]
    return x, y

def lsst_pixel_to_world(x, y, visit_image):
    wcs = visit_image.wcs
    if isinstance(x, (int, float)):
        pixel = geom.Point2D(x, y)
        sky_coord = wcs.pixelToSky(pixel)
        ra = sky_coord.getRa().asDegrees()
        dec = sky_coord.getDec().asDegrees()
    else:
        pixel_coords = [geom.Point2D(px, py) for px, py in zip(x, y)]
        sky_coords = [wcs.pixelToSky(p) for p in pixel_coords]
        ra = [c.getRa().asDegrees() for c in sky_coords]
        dec = [c.getDec().asDegrees() for c in sky_coords]
    return ra, dec

def astropy_world_to_pixel(ra, dec, wcs, origin = 0):
    coord = SkyCoord(ra, dec, unit='deg')
    x, y = skycoord_to_pixel(coord, wcs, origin=origin)
    return x, y

def astropy_pixel_to_world(x, y, wcs, origin=0):
    skycoord = pixel_to_skycoord(x, y, wcs, origin=origin)
    return skycoord.ra.deg, skycoord.dec.deg

def lsst_refine_wcs_astropy(visit_image, n_points=10, projection='TAN', fit_distortion=None):

    ny, nx = visit_image.image.array.shape
    # Sample pixel grid
    x_vals = np.linspace(25, nx - 25, n_points)
    y_vals = np.linspace(25, ny - 25, n_points)
    xx, yy = np.meshgrid(x_vals, y_vals)
    matched_x = xx.ravel()
    matched_y = yy.ravel()

    xy0 = visit_image.getXY0()
    ra, dec = lsst_pixel_to_world(matched_x + xy0.getX(), matched_y + xy0.getY(), visit_image)
    
    sky_coords = SkyCoord(ra=ra, dec=dec, unit='deg')
    #matched_x, matched_y = lsst_world_to_pixel(catalog['ra'], catalog['dec'], visit_image)
    #matched_x = np.asarray(matched_x)
    #matched_y = np.asarray(matched_y)
    new_wcs = fit_wcs_from_points(xy=(matched_x, matched_y), world_coords=sky_coords, projection=projection, sip_degree=fit_distortion)
    return new_wcs

def safe_cutout2d(visit_image, ra, dec, cutout_size=(2000, 2000), mask_type = ["BAD", "SAT", "INTRP", "CR", "EDGE", "SUSPECT", "NO_DATA", "SENSOR_EDGE", "CLIPPED", "CROSSTALK", "UNMASKEDNAN", "STREAK"]):
    """
    Create a Cutout2D that contains the original RA/Dec, shifting inward if near the edge.

    Parameters:
        data (2D ndarray): Image array.
        wcs (astropy.wcs.WCS): WCS for the image.
        ra, dec (float): Center coordinates in degrees.
        cutout_size (tuple): Desired cutout size in pixels.

    Returns:
        Cutout2D object.
    """
    if isinstance(cutout_size, (int, float)):
        cutout_size = (int(cutout_size), int(cutout_size))
    else:
        cutout_size = (int(cutout_size[0]), int(cutout_size[1]))

    data = visit_image.image.array
    mask = lsst_bad_mask(visit_image, mask_type = mask_type)
    sat_mask = lsst_bad_mask(visit_image, mask_type = ['SAT'])
    masked_values = data[sat_mask] 
    finite_values = masked_values[np.isfinite(masked_values)]
    SATURATE = np.nanmax(finite_values) if finite_values.size > 0 else 60000
    #SATURATE = np.max(data[sat_mask==True])
    #header = fits.Header(visit_image.getWcs().getFitsMetadata().toDict())
    #wcs = WCS(header)
    wcs = lsst_refine_wcs_astropy(visit_image, n_points=10)
        
    xcen, ycen = astropy_world_to_pixel(ra, dec, wcs)

    # Half size
    half_x = cutout_size[0] // 2
    half_y = cutout_size[1] // 2
    ny, nx = data.shape

    # Shift center inward if near edges
    xcen = np.clip(xcen, half_x, nx - half_x)
    ycen = np.clip(ycen, half_y, ny - half_y)

    pixel_center = (xcen, ycen)
    cutout = Cutout2D(data, position=pixel_center, size=cutout_size, wcs=wcs, mode='trim')
    cutout_mask = Cutout2D(mask, position=pixel_center, size=cutout_size, wcs=wcs, mode='trim')

    ccddata = CCDData(cutout.data, wcs=cutout.wcs, unit='adu')
    ccddata.mask = cutout_mask.data
    ccddata.meta['SATURATE'] = SATURATE
    ccddata.meta['sci_zp'] = 2.5 * np.log10(3631e9)
    return ccddata

def lsst_cutout_to_ccddata(cutout, saveas=None):
    ccddata = CCDData(cutout.data, wcs=cutout.wcs, unit='adu')
    return ccddata

def forced_phot(ra, dec, image, wcs, psf_data):
    xx, yy = np.mgrid[:psf_data.shape[0], :psf_data.shape[1]]
    psf_model = ImagePSF(psf_data/np.sum(psf_data), x_0=psf_data.shape[0]/2, y_0=psf_data.shape[1]/2, flux=1)
    bkgstat = MMMBackground()
    localbkg_estimator = LocalBackground(5, 10, bkgstat)
    init_params = QTable()
    _x, _y = astropy_world_to_pixel(ra, dec, wcs)
    init_params['x'] = [_x]
    init_params['y'] = [_y]
    fit_shape = (9,9)
    #bkgstat = MMMBackground()
    #localbkg_estimator = LocalBackground(5, 10, bkgstat)
    psfphot = PSFPhotometry(psf_model, fit_shape,
                            aperture_radius=7,
                            local_bkg_estimator=localbkg_estimator)
    try:
        phot = psfphot(image.data, init_params=init_params, mask=image.mask)
    except ValueError as e:
        if "completely masked" in str(e):
            return np.nan, np.nan, np.nan, np.nan, np.nan
        else:
            raise  # re-raise unexpected errors
    if phot[0]['flux_fit'] / phot[0]['flux_err'] <= 3 or phot[0]['flux_err'] == 0:
        psf_model.x_0.fixed = True
        psf_model.y_0.fixed = True
        psfphot = PSFPhotometry(psf_model, fit_shape,
                            aperture_radius=7,
                            local_bkg_estimator=None)
        phot = psfphot(image.data, init_params=init_params, mask = image.mask)
    flux_njy = phot[0]['flux_fit']
    flux_err = phot[0]['flux_err']
    mag = -2.5 * np.log10(flux_njy / 3631e9)
    magerr = (2.5 / np.log(10)) * (flux_err / flux_njy)
    upper_limit = -2.5 * np.log10(flux_err * 5 / 3631e9)

    return flux_njy, flux_err, mag, magerr, upper_limit