def run_analysis_list(my_list,ref_residual,ref_image,z,mask_=None,rms=None,
                      sigma=6):
    results_conc_compact = []
    missing_data_im = []
    missing_data_re = []
#     z_d = {'VV705': 0.04019,'UGC5101':0.03937,'UGC8696':0.03734, 'VV250':0.03106}
    if rms is None:
        rms = mad_std(load_fits_data(ref_residual))
    if mask_ is None:
        _, mask_ = mask_dilation(ref_image,#imagelist_vla[k],
                                 sigma=sigma, iterations=2,
                                    dilation_size=None, PLOT=True)

    for i in tqdm(range(len(my_list))):
    # for i in tqdm(range(0,3)):
        crop_image = my_list[i]
        crop_residual = ref_residual#residuallist_vla[k]
        processing_results_model_compact = {} #store calculations only for source
        processing_results_model_compact['#modelname'] = os.path.basename(crop_image)

    #     processing_results_source,mask= measures(crop_image,crop_residual,z=zd,deblend=False,apply_mask=True,
    #                            results_final = processing_results_source,
    #                    plot_catalog = False,bkg_sub=False,bkg_to_sub = None,mask_component=None,
    #                    npixels=500,fwhm=121,kernel_size=121,sigma_mask=7.0,last_level=3.0,
    #                                              iterations=3,dilation_size=7,
    #                    do_PLOT=True,show_figure=True,add_save_name='')
        processing_results_model_compact, _, _ = measures(imagename=crop_image,
                                                residualname=crop_residual,
                                                z=z,rms=rms,
                                                mask = mask_,
#                                                 mask_component=mask_,
                                                do_petro=False,
                                                results_final=processing_results_model_compact,
                                                do_PLOT=True,dilation_size=None,
                                                apply_mask=False)
        results_conc_compact.append(processing_results_model_compact)
#     return(results_conc_compact)
    return(processing_results_model_compact)



r"""
 _____ _ _      
|  ___(_) | ___ 
| |_  | | |/ _ \
|  _| | | |  __/
|_|   |_|_|\___|

  ___                       _   _             
 / _ \ _ __   ___ _ __ __ _| |_(_) ___  _ __  
| | | | '_ \ / _ \ '__/ _` | __| |/ _ \| '_ \ 
| |_| | |_) |  __/ | | (_| | |_| | (_) | | | |
 \___/| .__/ \___|_|  \__,_|\__|_|\___/|_| |_|
      |_|   
#File Operations
"""


def get_list_names(root_path,prefix,which_data,source,sub_comp='',
                   version='v2',cutout_folder=''):
    path = root_path+\
           'data_analysis/LIRGI_sample/analysis_results/processing_images/'+\
           which_data+'/'+source+'/wsclean_images_'+\
           version+'/MFS_images/'+cutout_folder
    pathr = root_path+\
            'data_analysis/LIRGI_sample/analysis_results/processing_images/'+\
            which_data+'/'+source+'/wsclean_images_'+\
            version+'/MFS_residuals/'+cutout_folder

#     prefix = '*-MFS-image.fits'

    imlist = (glob.glob(path+prefix))
    imlist.sort()
    positives = []
    negatives = []
    for it in imlist:
        if '.-multiscale..-' in it:
            negatives.append(it)
#         if "taper_.-" in it:
#             negatives.append(it)
        else:
            positives.append(it)
    negatives.reverse()
#     negatives.sort()

    imagelist_sort = []
    for it in negatives:
        imagelist_sort.append(it)
    for it in positives:
        imagelist_sort.append(it)
    # em = [em[2],em[-1]]
    # i = 0
    # for image in imagelist_sort:
    #     print(i,'>>',os.path.basename(image))
    #     i=i+1

    imagelist_sort_res = []
    if cutout_folder == '':
        replacement = ['-image','-residual']
    else:
        if sub_comp =='':
            replacement = ['-image','-residual']
        else:
            replacement = ['image.cutout'+sub_comp+'.fits',
                           'residual.cutout'+sub_comp+'.fits']
    for i in range(len(imagelist_sort)):
        imagelist_sort_res.append(pathr +
                                  os.path.basename(imagelist_sort[i]).
                                  replace(replacement[0],replacement[1]))
    # i = 0
    # for image in imagelist_sort_res:
    #     print(i,'>>',os.path.basename(image))
    #     i=i+1
    return(np.asarray(imagelist_sort),np.asarray(imagelist_sort_res))




def get_fits_list_names(root_path,prefix='*.fits'):
    imlist = (glob.glob(root_path+prefix))
    imlist.sort()
    i = 0
    for image in imlist:
        print(i,'>>',os.path.basename(image))
        i=i+1
    return(imlist)

# def read_imfit_params(fileParams):
#     dlines = [line for line in open(fileParams) if len(line.strip()) > 0 and line[0] != "#"]
#     values = []
#     temp = []
#     for line in dlines:
#         if line.split()[0] == 'FUNCTION':
#             pass
#         else:
#             temp.append(float(line.split()[1]))
#         if line.split()[0] == 'r_e':
#             #         values['c1'] = {}
#             values.append(np.asarray(temp))
#             temp = []

#     if dlines[-2].split()[1] == 'FlatSky':
#         values.append(np.asarray(float(dlines[-1].split()[1])))
#     return (values)


#: Label columns every row of a decomposition table carries. They are written in
#: this order, ahead of the `measures()` columns, so the table is readable when
#: printed and so `pd.concat` across images/frequencies lines up.
DECOMP_LABEL_COLUMNS = ('imagename', 'freq', 'kind', 'comp_ID', 'region_ID',
                        'domain', 'is_compact', 'has_compact', 'n_comps_region',
                        'region_area_completeness', 'region_flux_completeness',
                        'region_overlap_fraction')

#: Allowed values of the `kind` column.
#:
#:   total          the whole source, measured on the data
#:   component      one fitted model component
#:   compact_sum    the sum of the components listed in `comp_ids`
#:   diffuse_sum    data minus `compact_sum` (DATA-driven, not the diffuse model)
#:   region_data    one detected region, measured on the data
#:   region_diffuse one detected region, minus that region's compact components
#:   decomposition  the `dec_*` scalars from `plot_decomp_results`
DECOMP_KINDS = ('total', 'component', 'compact_sum', 'diffuse_sum',
                'region_data', 'region_diffuse', 'decomposition')


def decomp_rows(props, kind, imagename=None, freq=None, domain='data',
                comp_ID=0, region_ID=0, is_compact=None, has_compact=None,
                n_comps_region=None, region_area_completeness=None,
                region_flux_completeness=None, region_overlap_fraction=None):
    """
    Tag one `measures()` result (or a list of them) with the decomposition
    labels, returning a list of flat dicts ready for `pd.DataFrame`.

    This is deliberately a labelling function and nothing more -- it does not
    measure, derive or rename anything. Every existing DataFrame keeps its own
    values; the long table is these same rows with `kind`/`comp_ID`/`domain`
    attached so they can be concatenated and filtered instead of being pulled
    apart by hand.

    Parameters
    ----------
    props : dict or sequence of dict
        One or more `measures()` property dicts.
    kind : str
        One of `DECOMP_KINDS`.
    comp_ID, region_ID : int
        1-indexed; 0 means "not a single component" / "not a single region".
    domain : str
        'data', 'conv' or 'deconv'.
    is_compact : bool, optional
        Component rows only: was this ID listed in `comp_ids`.
    has_compact, n_comps_region : optional
        Region rows only.
    region_area_completeness, region_flux_completeness : float, optional
        Region rows only, and the same for every region of one image: the
        fraction of the reference aperture's area and flux that the union of all
        region apertures covered. Below 1.0 means part of `mask_region` is
        disconnected from every deblended core, which is what explains
        sum(region flux) < total_flux_mask.
    region_overlap_fraction : float, optional
        Region rows only: how much the region apertures overlap each other, as a
        fraction of their union. 0.0 means a clean partition. Read it together
        with the completeness above -- apertures can cover the reference mask
        fully and still double-count, which shows up here and nowhere else.

    Returns
    -------
    list of dict
    """
    if isinstance(props, dict):
        props = [props]
    rows = []
    for entry in props:
        row = {'kind': kind, 'comp_ID': int(comp_ID),
               'region_ID': int(region_ID), 'domain': domain,
               'is_compact': is_compact, 'has_compact': has_compact,
               'n_comps_region': n_comps_region,
               'region_area_completeness': region_area_completeness,
               'region_flux_completeness': region_flux_completeness,
               'region_overlap_fraction': region_overlap_fraction}
        if imagename is not None:
            row['imagename'] = os.path.basename(imagename)
        if freq is not None:
            row['freq'] = freq
        # The measured columns win over anything above sharing their name, so a
        # `measures()` result that already carries e.g. `comp_ID` is not
        # silently overwritten by the label.
        row.update(entry)
        rows.append(row)
    return rows


def assemble_decomp_table(rows):
    """
    Turn accumulated `decomp_rows` output into a DataFrame with the label
    columns first and `comp_ID`/`region_ID` as integers.

    Empty input gives an empty frame carrying just the label columns, so callers
    can concatenate unconditionally.
    """
    if not rows:
        return pd.DataFrame(columns=list(DECOMP_LABEL_COLUMNS))
    df = pd.DataFrame(rows)
    for col in ('comp_ID', 'region_ID'):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce').fillna(0).astype(int)
    lead = [c for c in DECOMP_LABEL_COLUMNS if c in df.columns]
    return df[lead + [c for c in df.columns if c not in lead]]


def model_component_dilation_size(model_list, which_model):
    """Dilation size `compute_model_properties` uses for a model list."""
    if which_model == 'conv':
        return get_dilation_size(model_list[0])
    return 2


# Aperture threshold for a SKY-FREE model component (noiseless): the data-style 5 sigma cut only truncates
# the wings of extended components (phase-4 mocks: extended flux 0.93 -> 0.99 of the model integral at 1
# sigma; compact components are unchanged at 1.000). See model_component_mask.
MODEL_APERTURE_SIGMA = 1.0


def model_component_mask(model_component, rms, mask_region=None, sigma_mask=5.0,
                         dilation_size=2, iterations=2, PLOT=False, bkg=None,
                         return_fallback=False):
    """
    The measurement mask of ONE fitted model component, exactly as
    `compute_model_properties` builds it. The caller multiplies by `mask_region`
    (as `compute_model_properties` does when it passes `mask_component * mask_region`
    to `measures`).

    `bkg`: the sky map s_a*bkg that every saved component image carries
    (`_generate_model_components`; FITS path or array). With it (as morphen
    calls it since 2026-12-13) the mask is built on the sky-free component,
    component - bkg: a `mask_dilation` at `MODEL_APERTURE_SIGMA * rms` (1 sigma:
    the image is noiseless, so a 5 sigma cut would only cut the wings); a component that
    never reaches that level gets its own footprint, >= 0.5 x its peak inside
    `mask_region`, dilated as usual (fallback = True). Before, the mask was built
    on component + sky, so the residual's noise peaks shaped every aperture, and
    a faint component fell back to the whole `mask_region`, where its 'flux' was
    the residual's sum (the same S_err for every faint component).
    Without `bkg` (external callers): the component image as given, falling back
    to `mask_region` when empty. `return_fallback=True` also returns the flag.

    Shared with `model_size_errors_from_covariance` so that the fit-propagated
    size errors are measured inside the very same aperture.
    """
    _load = lambda a: load_fits_data(a) if isinstance(a, str) else a
    image = model_component
    if bkg is not None:
        image = np.asarray(_load(model_component), dtype=float) - np.asarray(_load(bkg), dtype=float)
    _, mask_component = mask_dilation(image,
                                      rms=rms,
                                      sigma=(sigma_mask if bkg is None
                                             else min(sigma_mask, MODEL_APERTURE_SIGMA)),
                                      dilation_size=dilation_size,
                                      iterations=iterations,
                                      PLOT=PLOT)
    fallback = False
    if np.nansum(mask_component) == 0 and mask_region is not None:
        fallback = True
        mask_component = mask_region
        if bkg is not None:
            peak = np.nanmax(np.where(np.asarray(mask_region, dtype=bool), image, np.nan))
            if np.isfinite(peak) and peak > 0:
                _, foot = mask_dilation(image, rms=peak, sigma=0.5,
                                        dilation_size=dilation_size,
                                        iterations=iterations, PLOT=False)
                if np.nansum(foot * mask_region) > 0:
                    mask_component = foot
    if return_fallback:
        return mask_component, fallback
    return mask_component


def compute_model_properties(model_list,  # the model list of each component
                             which_model,  # `convolved` or `deconvolved`?
                             residualname,
                             rms,  # the native rms from the data itself.
                             mask_region = None,
                             z=None,
                             sigma_mask=5.0,
                             last_level = 1.5,
                             vmin_factor=1.0,
                             iterations = 2,
                             verbose=0,
                             do_petro=True,
                             petro_fallback=True,
                             radii_err_floor=None,
                             bkg_image=None):
    """
    Helper function function to calculate model component properties.

    `do_petro` / `petro_fallback` are passed to `measures` (defaults = the
    original behaviour: Petrosian properties computed).

    `radii_err_floor` (default None: no effect) maps the 1-based component
    index to a {fraction: sigma_px} dict, passed to `measures` so that the
    component's C*radii_err become max(growth-curve error, sigma). It is
    produced by `model_size_errors_from_covariance` (image_fitting.py) from the
    fit covariance. The mask used for each component is built by
    `model_component_mask`, the same helper that function uses.

    `bkg_image` is the sky map s_a*bkg that was added to every image of `model_list` (FITS path or
    array; `run_image_fitting` passes it). Each component is then measured on component - bkg_image,
    with its aperture built on that same sky-free image (`model_component_mask`); a component that
    never reaches `sigma_mask * rms` is measured inside its own footprint and gets
    `mask_fallback = True`. Without it (external callers) the images are measured as given.
    (Before 2026-12-13 the sky was measured with every component: on Arp299-A that added ~15% to the
    summed knot flux, and a faint component got the residual's sum over the whole region.)

    For each model component fitted to a data using the sercic profile, perform morphometry on each
    component image, both deconvolved and convolved images.
    """
    model_properties = {}
    kk = 1
    # if which_model == 'conv':
    #     rms_model = rms
    #     dilation_size = 2
    # if which_model == 'deconv':
    #     rms_model = rms/len(model_list)
    #     dilation_size = 2
    if which_model == 'conv':
        dilation_size = dilation_size = get_dilation_size(model_list[0])
    if which_model == 'deconv':
        dilation_size = 2

    if verbose >= 1:
        print(f' ++==>> Dilation size = {dilation_size}')
        print(f' ++==>> Iterations = {iterations}')
        show_figure = True
    else:
        show_figure = False

    if isinstance(bkg_image, str):
        bkg_image = load_fits_data(bkg_image)

    for model_component in model_list:
        try:
            print('Computing properties of model component: ', os.path.basename(model_component))
            model_component_data = load_fits_data(model_component)
            if which_model == 'conv':
                rms_model = rms
            if which_model == 'deconv':
                # rms_model = mad_std(model_component_data) + rms
                """testing"""
                rms_model = rms
            # if verbose >= 1:
            #     print(' --==>> STD RMS of model component: ', rms_model)
            #     print(' --==>> STD RMS of model bkg: ', rms)
            #     print(' --==>> Ratio rms_model/rms_bkg: ', rms_model/rms)

            mask_component, fallback = model_component_mask(model_component,
                                                  rms=rms_model,
                                                  mask_region=mask_region,
                                                  sigma_mask=sigma_mask,
                                                  dilation_size=dilation_size,
                                                  iterations=iterations,
                                                  PLOT=True, bkg=bkg_image,
                                                  return_fallback=True)
            fallback = fallback and (bkg_image is not None)
            if fallback:
                print(f'  !!>> {os.path.basename(model_component)} never reaches '
                      f'{sigma_mask:g} x rms: measured on the background-free '
                      f'component inside its own footprint (mask_fallback=True).')


            # print('number of pixesl in model mask = ', np.sum(mask_component))
            # print('number of pixesl in model mask * regions mask = ', np.sum(mask_component*mask_region))
            # print('number of pixesl in regions mask = ', np.sum(mask_region))

            properties, _, _ = measures(imagename=model_component,
                                            residualname=residualname,
                                            z=z,
                                            sigma_mask=sigma_mask,
                                            last_level = last_level,
                                            vmin_factor=vmin_factor,
                                            dilation_size=dilation_size,
                                            mask = mask_region,
                                            mask_component=mask_component * mask_region,
                                            show_figure = show_figure,
                                            apply_mask=False,
                                            data_2D=(np.asarray(model_component_data, dtype=float)
                                                     - np.asarray(bkg_image, dtype=float)
                                                     if bkg_image is not None else None),
                                            rms=rms_model,
                                            do_petro=do_petro,
                                            petro_fallback=petro_fallback,
                                            radii_err_floor=(None if radii_err_floor is None
                                                             else radii_err_floor.get(kk)),
                                            # intrinsic model: no beam to remove
                                            deconvolved_model=(which_model == 'deconv'))

            model_properties[f"model_c_{which_model}_{kk}_props"] = properties.copy()
            if fallback:
                model_properties[f"model_c_{which_model}_{kk}_props"]['mask_fallback'] = True
            # model_properties[f"model_c_{which_model}_{kk}_props"]['model_file'] = model_component
            model_properties[f"model_c_{which_model}_{kk}_props"]['comp_ID'] = kk
            model_properties[f"model_c_{which_model}_{kk}_props"][
                'model_file'] = os.path.basename(model_component)
            kk = kk + 1
        except:
            empty_properties = {key: np.nan for key in model_properties[f"model_c_{which_model}_{1}_props"].keys()}
            model_properties[f"model_c_{which_model}_{kk}_props"] = empty_properties.copy()
            model_properties[f"model_c_{which_model}_{kk}_props"]['comp_ID'] = kk
            model_properties[f"model_c_{which_model}_{kk}_props"][
                'model_file'] = os.path.basename(model_component)
            print('Error computing properties of model component: ', os.path.basename(model_component))
            kk = kk + 1

    return (model_properties)



def format_nested_data(nested_data):
    """
    Format to a data frame a list of nested dictionaries.

    Parameters
    ----------
    nested_data : list of dictionaries
        The list of dictionaries to be formatted.

    Returns
    -------
    df : pandas.DataFrame
        The formatted data frame.
    """
    processed_data = []
    for item in nested_data:
        for model_name, props in item.items():
            props['model_name'] = model_name  # Add the model name to the dictionary
            processed_data.append(props)
    df = pd.DataFrame(processed_data)
    return(df)


def adjust_arrays(a, b):
    len_a, len_b = len(a), len(b)

    # If a is shorter, pad it with NaN values
    if len_a < len_b:
        a = np.pad(a, (0, len_b - len_a), 'constant', constant_values=np.nan)
    # If b is shorter, pad it with NaN values
    elif len_b < len_a:
        b = np.pad(b, (0, len_a - len_b), 'constant', constant_values=np.nan)

    return a, b


# import numpy as np
# import pandas as pd
PRINT_INFO_LEVELS = ('simple', 'full')

def _factor(f, row):
    """Resolve a conversion factor: a number is constant, a str is a column name."""
    return row[f] if isinstance(f, str) else f


def _has_err(row, ecol):
    """True if the error column exists for this row and is a finite number."""
    if ecol is None:
        return False
    e = row[ecol]
    try:
        return bool(np.isfinite(float(e)))
    except (TypeError, ValueError):
        return False


def _check_print_info(print_info):
    if print_info not in PRINT_INFO_LEVELS:
        raise ValueError(f"print_info must be one of {PRINT_INFO_LEVELS}, "
                         f"got {print_info!r}")

def _with_derived_columns(df):
    """
    Return a copy of `df` with derived columns added when they are missing:

      local_snr     = peak_of_flux / local_rms
      local_snr_err = peak_error   / local_rms   (noise on local_rms ignored)

    `local_rms` is the noise measured inside the region itself (residual map,
    or sigma-clipped image when no residual was given), so this SNR differs
    from `peak_snr`, which uses the global map std. A `local_snr` column
    already present in `df` is left untouched.
    """
    out = df.copy()
    if ('local_snr' not in out.columns
            and {'peak_of_flux', 'local_rms'} <= set(out.columns)):
        lrms = pd.to_numeric(out['local_rms'], errors='coerce')
        lrms = lrms.where(lrms > 0)                     # 0/neg rms -> NaN SNR
        out['local_snr'] = pd.to_numeric(out['peak_of_flux'], errors='coerce') / lrms
        if 'peak_error' in out.columns:
            out['local_snr_err'] = (pd.to_numeric(out['peak_error'], errors='coerce')
                                    / lrms)
    return out


# Columns shown with print_info='simple', in display order.
SIMPLE_MORPHO_COLS = [
    'total_flux_mask',
    'peak_of_flux',
    'C50radii_major',
    'C50radii_minor',
    'C95radii_major',
    'C95radii_minor',
    'local_rms',
    'local_snr',
]

def build_morpho_specs(print_info='full'):
    """
    Declarative spec for the final measurement table. One entry per printed
    column. Keys:
      'col'   : value column name (required)
      'err'   : uncertainty column name (optional)
      'units' : list of (label, factor). factor is a constant (e.g. 1000 for
                Jy->mJy) or a column name resolved per row ('cell_size' for
                pixel->arcsec). Use 1 for pass-through / already-correct units,
                and None for text columns (printed/saved as-is).
      'fmt'   : format spec (default '.3f')

    print_info : 'full'   -> every column below (the original table).
                 'simple' -> only SIMPLE_MORPHO_COLS: total flux, peak,
                             a/b at 50% and 95%, local_rms and local_snr.

    Conversions:
      cell_size : pixel -> arcsec  (radial / size quantities)
      1000      : Jy -> mJy        (fluxes, peaks, rms)
      1         : identity         (dimensionless, degrees, counts, already-arcsec)
      None      : text (no conversion, no formatting)

    Sizes:
      CXXradii        circularised radius sqrt(A/pi) = sqrt(a*b) -- NOT a semi-axis
      CXXradii_major  semi-major axis  a = R / sqrt(q_eff)
      CXXradii_minor  semi-minor axis  b = R * sqrt(q_eff)
    Shape (all errors are 1-sigma, from the beam-correlated bootstrap):
      q_eff +/- sigma_q_eff   axis ratio used for the major/minor conversion
      q_convex +/- q_convex_err, PA_convex +/- PA_convex_err
      PA_convex is CCW from the image +x axis, NOT east of north (for the usual
      CDELT1 < 0 orientation, PA_EoN = (PA_convex - 90) mod 180).
      sigma_q_method  'bootstrap_beam' / 'bootstrap_white' / 'rule'
      PA_EoN = PA_convex converted to east of north (CDELT1-aware).
    Deconvolved size / brightness temperature (radio; see
    brightness_temperature_props): fwhm_deconv_major/minor [arcsec] are upper
    limits where resolved_major/minor is False; Tb_peak is beam-averaged (a
    lower limit); Tb_size uses the deconvolved size, flagged
    'ok' / 'lower_limit' / 'unresolved'.
    Noise:
      local_rms   noise inside the measured region (see compute_local_rms)
      local_snr   peak_of_flux / local_rms, derived by _with_derived_columns
    """
    _check_print_info(print_info)
    full = [
        {'col': 'total_flux_mask',        'err': 'total_flux_error',
         'units': [('mJy', 1000)],                          'fmt': '.3f'},
        {'col': 'peak_of_flux',           'err': 'peak_error',
         'units': [('mJy/bm', 1000)],                       'fmt': '.3f'},
        {'col': 'C50radii',               'err': 'C50radii_err',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'C50radii_major',         'err': 'C50radii_major_err',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'C50radii_minor',         'err': 'C50radii_minor_err',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'C95radii',               'err': 'C95radii_err',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'C95radii_major',         'err': 'C95radii_major_err',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'C95radii_minor',         'err': 'C95radii_minor_err',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'q_eff',                  'err': 'sigma_q_eff',
         'units': [('', 1)],                                'fmt': '.3f'},
        {'col': 'sigma_q_method',
         'units': [('', None)]},
        {'col': 'q_convex',               'err': 'q_convex_err',
         'units': [('', 1)],                                'fmt': '.3f'},
        {'col': 'PA_convex',              'err': 'PA_convex_err',
         'units': [('deg', 1)],                             'fmt': '.2f'},
        {'col': 'convex_major_diameter',  'err': 'convex_major_diameter_err',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'convex_minor_diameter',  'err': 'convex_minor_diameter_err',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'PA_EoN',                 'err': 'PA_EoN_err',
         'units': [('deg', 1)],                             'fmt': '.2f'},
        {'col': 'fwhm_deconv_major',      'err': 'fwhm_deconv_major_err',
         'units': [('arcsec', 1)],                          'fmt': '.4f'},
        {'col': 'fwhm_deconv_minor',      'err': 'fwhm_deconv_minor_err',
         'units': [('arcsec', 1)],                          'fmt': '.4f'},
        {'col': 'resolved_major',
         'units': [('', None)]},
        {'col': 'resolved_minor',
         'units': [('', None)]},
        {'col': 'Tb_peak',                'err': 'Tb_peak_err',
         'units': [('K', 1)],                               'fmt': '.4g'},
        {'col': 'Tb_size',                'err': 'Tb_size_err',
         'units': [('K', 1)],                               'fmt': '.4g'},
        {'col': 'Tb_size_flag',
         'units': [('', None)]},
        {'col': 'C1',                     'err': 'C1_err',
         'units': [('', 1)],                                'fmt': '.3f'},
        {'col': 'C2',                     'err': 'C2_err',
         'units': [('', 1)],                                'fmt': '.3f'},
        {'col': 'TvPA',
         'units': [('deg', 1)],                             'fmt': '.2f'},
        {'col': 'Tvlength',
         'units': [('arcsec', 'cell_size')],                'fmt': '.4f'},
        {'col': 'rms_residual',
         'units': [('mJy/bm', 1000)],                       'fmt': '.4f'},
        {'col': 'local_rms',
         'units': [('mJy/bm', 1000)],                       'fmt': '.4f'},
        {'col': 'number_of_beams_in_mask',
         'units': [('', 1)],                                'fmt': '.1f'},
        {'col': 'bmajor',
         'units': [('arcsec', 1)],                          'fmt': '.3f'},
    ]
    if print_info == 'full':
        return full

    by_col = {s['col']: s for s in full}
    by_col['local_snr'] = {'col': 'local_snr', 'err': 'local_snr_err',
                           'units': [('', 1)], 'fmt': '.1f'}
    return [by_col[c] for c in SIMPLE_MORPHO_COLS]


def _iter_output_columns(df, specs):
    """Yield (header, value_col, err_col, factor, fmt) for each output column."""
    for s in specs:
        if s['col'] not in df.columns:
            continue
        err = s.get('err') if s.get('err') in df.columns else None
        fmt = s.get('fmt', '.3f')
        for label, f in s['units']:
            header = f"{s['col']} ({label})" if label else s['col']
            yield header, s['col'], err, f, fmt

def _resolve_specs(print_info, specs, coord_specs):
    """Defaults for specs/coord_specs. Explicitly passed specs always win.
    'simple' shows no RA/Dec columns unless coord_specs is passed."""
    _check_print_info(print_info)
    if specs is None:
        specs = build_morpho_specs(print_info)
    if coord_specs is None:
        coord_specs = build_coord_specs() if print_info == 'full' else []
    return specs, coord_specs

def print_morpho_table(df, specs=None, coord_specs=None,
                       id_col='comp_ID', freq_col='freq', print_info='full'):
    """
    Pretty-print selected quantities with per-column unit conversions and
    paired uncertainties. comp_ID == 0 (whole source) shown as 'whole'.
    RA/Dec position columns (coord_specs) are appended as formatted strings.
    A NaN uncertainty (e.g. bootstrap switched off) prints the value alone.

    print_info : 'full'   -> all quantities + RA/Dec columns (original table).
                 'simple' -> total_flux_mask, peak_of_flux, C50/C95 major and
                             minor, local_rms, local_snr; no RA/Dec columns
                             (pass coord_specs explicitly to add them back).
    """
    import mlibs
    specs, coord_specs = _resolve_specs(print_info, specs, coord_specs)
    df = _with_derived_columns(df)
    coord_specs = [c for c in coord_specs if c['col'] in df.columns]

    t = mlibs.PrettyTable()
    fields = ['comp_ID', 'freq (GHz)']
    for header, _, _, _, _ in _iter_output_columns(df, specs):
        fields.append(header)
    for c in coord_specs:
        fields.append(c['header'])
    t.field_names = fields

    ids = pd.to_numeric(df[id_col], errors='coerce')
    for i, (_, row) in enumerate(df.iterrows()):
        label = 'whole' if ids.iloc[i] == 0 else f"{int(ids.iloc[i])}"
        values = [label, f"{row[freq_col] / 1e9:.4f}"]
        for _, vcol, ecol, f, fmt in _iter_output_columns(df, specs):
            if f is None:                               # text column
                values.append(str(row[vcol]))
                continue
            k = _factor(f, row)
            v = row[vcol] * k
            if _has_err(row, ecol):
                values.append(f"{v:{fmt}} ± {row[ecol] * k:{fmt}}")
            else:
                values.append(f"{v:{fmt}}")
        for c in coord_specs:
            values.append(_format_coord_cell(row[c['col']], c))
        t.add_row(values)

    print(t)
    return t


def save_morpho_csv(df, path, specs=None, coord_specs=None,
                    id_col='comp_ID', freq_col='freq', coord_split=True,
                    print_info='full'):
    """
    Save the converted quantities to CSV. Values and errors are numeric
    (converted to the target units); value and error get separate columns.
    Header labels carry the unit, matching the printed table. Text columns
    (factor None, e.g. sigma_q_method) are written as-is.

    coord_split : if True, RA/Dec columns are written as two numeric columns
                  ('<header> RA (deg)', '<header> Dec (deg)') in decimal degrees;
                  if False, one formatted string column per coordinate.
    print_info  : 'full' or 'simple', same column selection as print_morpho_table.
    """
    specs, coord_specs = _resolve_specs(print_info, specs, coord_specs)
    df = _with_derived_columns(df)
    coord_specs = [c for c in coord_specs if c['col'] in df.columns]

    out = pd.DataFrame()
    out['comp_ID'] = pd.to_numeric(df[id_col], errors='coerce').astype('Int64')
    out['freq_GHz'] = df[freq_col].values / 1e9

    for header, vcol, ecol, f, _ in _iter_output_columns(df, specs):
        if f is None:                                   # text column
            out[header] = df[vcol].values
            continue
        k = df[f].values if isinstance(f, str) else f
        out[header] = pd.to_numeric(df[vcol], errors='coerce').values * k
        if ecol is not None:
            out[f"{header} err"] = pd.to_numeric(df[ecol], errors='coerce').values * k

    for c in coord_specs:
        parsed = df[c['col']].apply(_parse_radec)
        if coord_split:
            out[f"{c['header']} RA (deg)"]  = [p[0] for p in parsed]
            out[f"{c['header']} Dec (deg)"] = [p[1] for p in parsed]
        else:
            out[c['header']] = df[c['col']].apply(lambda v: _format_coord_cell(v, c))

    out.to_csv(path, index=False)
    print(f"Saved {len(out)} rows x {out.shape[1]} cols -> {path}")
    return out


# ---------------------------------------------------------------------------
# LaTeX export (transposed: one row per component, S column per frequency)
# ---------------------------------------------------------------------------

def build_latex_specs():
    """
    Column layout for the compact LaTeX table. Two kinds of columns:

    Per-frequency (one output column per frequency present):
      {'kind': 'perfreq', 'col', 'err', 'factor', 'fmt',
       'header': callable(freq_ghz)->str}

    Per-component (single value, taken from the lowest-frequency row):
      {'kind': 'single', 'col', 'err'(opt), 'factor', 'fmt', 'header': str}

    factor: constant, or column name resolved on the source row.
    R50/R95 are circularised radii sqrt(a*b); a/b are the semi-major/minor axes.
    PA is the major-axis position angle east of north (`PA_EoN`).
    """
    return [
        {'kind': 'perfreq', 'col': 'total_flux_mask', 'err': 'total_flux_error',
         'factor': 1000, 'fmt': '.1f',
         'header': lambda ghz: rf'$S_{{{_band(ghz)}}}$'},
        {'kind': 'single', 'col': 'C50radii', 'err': 'C50radii_err',
         'factor': 'cell_size', 'fmt': '.3f', 'header': r'$R_{50}$'},
        {'kind': 'single', 'col': 'C50radii_major', 'err': 'C50radii_major_err',
         'factor': 'cell_size', 'fmt': '.3f', 'header': r'$a_{50}$'},
        {'kind': 'single', 'col': 'C50radii_minor', 'err': 'C50radii_minor_err',
         'factor': 'cell_size', 'fmt': '.3f', 'header': r'$b_{50}$'},
        {'kind': 'single', 'col': 'C95radii', 'err': 'C95radii_err',
         'factor': 'cell_size', 'fmt': '.3f', 'header': r'$R_{95}$'},
        {'kind': 'single', 'col': 'C95radii_major', 'err': 'C95radii_major_err',
         'factor': 'cell_size', 'fmt': '.3f', 'header': r'$a_{95}$'},
        {'kind': 'single', 'col': 'C95radii_minor', 'err': 'C95radii_minor_err',
         'factor': 'cell_size', 'fmt': '.3f', 'header': r'$b_{95}$'},
        {'kind': 'single', 'col': 'q_eff', 'err': 'sigma_q_eff',
         'factor': 1, 'fmt': '.2f', 'header': r'$q_{\mathrm{eff}}$'},
        # PA east of north. (Was PA_convex, which is CCW from the image +x
        # axis -- 90 deg off for the usual CDELT1 < 0 orientation.)
        {'kind': 'single', 'col': 'PA_EoN', 'err': 'PA_EoN_err',
         'factor': 1, 'fmt': '.1f', 'header': r'PA'},
        {'kind': 'single', 'col': 'convex_minor_diameter',
         'err': 'convex_minor_diameter_err',
         'factor': 'cell_size', 'fmt': '.3f', 'header': r'$D_{\mathrm{min}}$'},
        {'kind': 'single', 'col': 'convex_major_diameter',
         'err': 'convex_major_diameter_err',
         'factor': 'cell_size', 'fmt': '.3f', 'header': r'$D_{\mathrm{maj}}$'},
        {'kind': 'single', 'col': 'number_of_beams_in_mask',
         'factor': 1, 'fmt': '.1f', 'header': r'$N_{\Theta}$'},
        {'kind': 'single', 'col': 'TvPA',
         'factor': 1, 'fmt': '.2f', 'header': r'$\Theta$'},
    ]

def _band(freq_ghz):
    """Rough radio band letter from frequency in GHz (for S-column subscripts)."""
    bands = [(4, 8, 'C'), (8, 12, 'X'), (12, 18, 'Ku'),
             (18, 27, 'K'), (27, 40, 'Ka'), (1, 2, 'L'), (2, 4, 'S')]
    for lo, hi, name in bands:
        if lo <= freq_ghz < hi:
            return rf'\mathrm{{{name}}}'
    return rf'{freq_ghz:.0f}'


def to_latex_table(df, latex_specs=None, id_col='comp_ID', freq_col='freq',
                   source_names=None, table_title=None, path=None):
    """
    Build a compact LaTeX tabular: one row per component, per-frequency fluxes
    spread across S-columns, frequency-independent quantities taken from the
    lowest-frequency row of each component. Columns missing from `df` are
    skipped.

    source_names : dict {comp_id: 'Label'} for the Source column. comp_id is
                   matched numerically (0, 1, 2, ...).
    table_title  : optional \\multicolumn banner row.
    path         : if given, write the .tex; otherwise just return the string.

    PA is printed east of north (`PA_EoN`). Tables made before `PA_EoN` existed
    only have `PA_convex` (CCW from +x); for those it is converted here assuming
    the usual CDELT1 < 0 orientation, PA_EoN = (PA_convex - 90) mod 180.
    """
    if latex_specs is None:
        latex_specs = build_latex_specs()
    if 'PA_EoN' not in df.columns and 'PA_convex' in df.columns:
        df = df.copy()
        df['PA_EoN'] = (pd.to_numeric(df['PA_convex'], errors='coerce') - 90.0) % 180.0
        if 'PA_convex_err' in df.columns:
            df['PA_EoN_err'] = df['PA_convex_err']
    latex_specs = [s for s in latex_specs if s['col'] in df.columns]

    ids = pd.to_numeric(df[id_col], errors='coerce')
    freqs_ghz = np.sort((df[freq_col] / 1e9).unique())
    comp_ids = sorted(ids.dropna().unique())

    perfreq = [s for s in latex_specs if s['kind'] == 'perfreq']
    singles = [s for s in latex_specs if s['kind'] == 'single']

    # ---- header row ----
    heads = ['Source']
    for s in perfreq:
        for ghz in freqs_ghz:
            heads.append(s['header'](ghz))
    for s in singles:
        heads.append(s['header'])
    ncols = len(heads)

    def fac(f, row):
        return row[f] if isinstance(f, str) else f

    def fmt_pm(row, s):
        k = fac(s['factor'], row)
        v = row[s['col']] * k
        if s.get('err') and s['err'] in df.columns and _has_err(row, s['err']):
            return rf"{v:{s['fmt']}} $\pm$ {row[s['err']] * k:{s['fmt']}}"
        return f"{v:{s['fmt']}}"

    body = []
    for cid in comp_ids:
        sub = df[ids == cid]
        sub_ghz = (sub[freq_col] / 1e9)
        low_row = sub.loc[sub_ghz.idxmin()]     # lowest-freq row for singles

        label = None
        if source_names is not None:
            label = source_names.get(cid, source_names.get(int(cid),
                                     source_names.get(str(int(cid)))))
        if label is None:
            label = 'whole' if cid == 0 else f'{int(cid)}'

        cells = [label]
        # per-frequency flux columns
        for s in perfreq:
            for ghz in freqs_ghz:
                match = sub[np.isclose(sub_ghz.values, ghz)]
                if len(match):
                    r = match.iloc[0]
                    k = fac(s['factor'], r)
                    v = r[s['col']] * k
                    prefix = rf"({ghz:.1f})~"
                    if s.get('err') and s['err'] in df.columns and _has_err(r, s['err']):
                        cells.append(rf"{prefix}{v:{s['fmt']}} $\pm$ {r[s['err']] * k:{s['fmt']}}")
                    else:
                        cells.append(rf"{prefix}{v:{s['fmt']}}")
                else:
                    cells.append('--')
        # frequency-independent columns (from lowest-freq row)
        for s in singles:
            cells.append(fmt_pm(low_row, s))
        body.append(' & '.join(cells) + r' \\')

    # ---- assemble ----
    lines = [r'\begin{tabular}{' + 'c' + 'r' * (ncols - 1) + '}',
             r'\hline\hline']
    if table_title:
        lines.append(rf'\multicolumn{{{ncols}}}{{c}}{{\it {table_title}}} \\ \hline')
    lines.append(' & '.join(heads) + r' \\ \hline')
    lines.extend(body)
    lines.append(r'\hline')
    lines.append(r'\end{tabular}')
    tex = '\n'.join(lines)

    if path:
        with open(path, 'w') as fh:
            fh.write(tex + '\n')
        print(f"Wrote LaTeX table -> {path}")
    return tex


# ---------------------------------------------------------------------------
# RA/Dec coordinate columns  (values like (233.73842514, 23.50319123) in deg)
# ---------------------------------------------------------------------------

def _parse_radec(val):
    """Return (ra_deg, dec_deg) from a tuple/list/np.array or a '(ra, dec)' string."""
    if val is None or (np.isscalar(val) and pd.isna(val)):
        return (np.nan, np.nan)
    if isinstance(val, str):
        import ast
        try:
            val = ast.literal_eval(val.strip())
        except (ValueError, SyntaxError):
            nums = [float(x) for x in
                    val.replace('(', ' ').replace(')', ' ').replace(',', ' ').split()]
            val = nums
    ra, dec = float(val[0]), float(val[1])
    return (ra, dec)


def _radec_hmsdms(ra_deg, dec_deg, sep='hmsdms', precision=2):
    """Format decimal-degree RA/Dec as sexagesimal. Uses astropy if present,
    else a pure-python fallback."""
    if not np.isfinite(ra_deg) or not np.isfinite(dec_deg):
        return '--'
    try:
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        c = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame='icrs')
        return c.to_string('hmsdms', precision=precision)
    except ImportError:
        # RA in hours:min:sec, Dec in deg:arcmin:arcsec
        rh = ra_deg / 15.0
        rh_h = int(rh); rh_m = int((rh - rh_h) * 60)
        rh_s = (rh - rh_h - rh_m / 60) * 3600
        sign = '-' if dec_deg < 0 else '+'
        d = abs(dec_deg)
        dd = int(d); dm = int((d - dd) * 60); ds = (d - dd - dm / 60) * 3600
        return (f"{rh_h:02d}h{rh_m:02d}m{rh_s:0{3+precision}.{precision}f}s "
                f"{sign}{dd:02d}d{dm:02d}m{ds:0{3+precision}.{precision}f}s")


def build_coord_specs():
    """
    RA/Dec position columns. 'style': 'sexagesimal' (hms/dms) or 'decimal'.
    Printed/saved as a single 'RA Dec' string per column (no unit conversion,
    no uncertainty pairing).
    """
    return [
        {'col': 'peak_position_Ra_Dec',            'header': 'Peak RA/Dec',
         'style': 'sexagesimal', 'precision': 2},
        {'col': 'centroid_convex_position_Ra_Dec', 'header': 'Centroid RA/Dec',
         'style': 'sexagesimal', 'precision': 2},
    ]


def _format_coord_cell(val, spec):
    ra, dec = _parse_radec(val)
    if spec.get('style', 'sexagesimal') == 'decimal':
        if not (np.isfinite(ra) and np.isfinite(dec)):
            return '--'
        p = spec.get('precision', 6)
        return f"{ra:.{p}f} {dec:+.{p}f}"
    return _radec_hmsdms(ra, dec, sep='hmsdms', precision=spec.get('precision', 2))

def append_sed_to_df(df, comp_id, result_sed=None, params_sed=None,
                     id_col='comp_ID', prefix_lmfit='sed_', prefix_mcmc='sed_mcmc_'):
    """
    Append one component's SED fit onto its rows (all frequencies) in df.
    Call once per component with the results from your external
    do_fit_spec_RC_linear call.
    """
    mask = df[id_col] == comp_id
    if not mask.any():
        raise ValueError(f"No rows with {id_col} == {comp_id!r}. "
                         f"Found: {df[id_col].unique()}")

    def setcol(col, val):
        if col not in df.columns:
            df[col] = np.nan
        df.loc[mask, col] = val

    if result_sed is not None:
        for name, p in result_sed.params.items():
            setcol(f'{prefix_lmfit}{name}',     p.value)
            setcol(f'{prefix_lmfit}{name}_err', p.stderr)

    if params_sed is not None:
        for name, d in params_sed.items():
            setcol(f'{prefix_mcmc}{name}',       d['best'])
            setcol(f'{prefix_mcmc}{name}_lower', d['lower'])
            setcol(f'{prefix_mcmc}{name}_upper', d['upper'])

    return df



# =======================================================================================
# Helpers of the documented image-fitting / decomposition notebooks
# (paradigm_III/image_decomposition/*/*_image_fitting_decomposition_morphen_v1.0_documented.ipynb)
#
# One copy, used by every notebook as mlibs.<name>: edit here, then run reload_libs() in the notebook.
# Rows built by component_rows / diffuse_rows carry `kind`:
#   'component' : a fitted model component (c1, c2, ...)
#   'diffuse'   : data - compact, measured non-parametrically (diffuse, diffuse_r1, ...)
#   'model'     : the sum of the components (built in the notebook, section 13)
# =======================================================================================
import contextlib
import fnmatch


# ---------------------------------------------------------------------------------------
# Generic formatting
# ---------------------------------------------------------------------------------------
def fmt_pm(v, e=None, fmt='.3f'):
    """'v ± e' with format `fmt`; 'v' when e is missing, '--' when v is missing."""
    if v is None or not np.isfinite(v):
        return '--'
    if e is None or not np.isfinite(e):
        return f"{v:{fmt}}"
    return f"{v:{fmt}} ± {e:{fmt}}"


def sed_alpha(r, tag):
    """(best, err_low, err_high) of the spectral index fit `tag` of a row (MCMC if available)."""
    m, l = f'sed_{tag}_mcmc_alpha', f'sed_{tag}_alpha'
    if m in r and np.isfinite(r[m]):
        return r[m], r[m + '_lower'], r[m + '_upper']
    if l in r and np.isfinite(r[l]):
        e = r.get(l + '_err', np.nan)
        return r[l], e, e
    return np.nan, np.nan, np.nan


@contextlib.contextmanager
def quiet():
    """Silence morphen's prints and its INFO/WARNING logging (used in the multi-image loop, §11)."""
    lg = logging.getLogger('morphen')
    old = lg.level
    lg.setLevel(logging.ERROR)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            yield
    finally:
        lg.setLevel(old)


def _row_kind(r):
    """A row's `kind`. Older notebooks build their 'model' (sum) rows without a `kind` column: a missing or
    NaN kind is 'model' when comp == 'model', 'component' otherwise."""
    k = r.get('kind', None)
    if isinstance(k, str) and k:
        return k
    return 'model' if r.get('comp', None) == 'model' else 'component'


# ---------------------------------------------------------------------------------------
# Data preparation (sections 3-4): band of an image, cutouts of every band
# ---------------------------------------------------------------------------------------
def band_of_file(fname, band_names, prefixes):
    """Band name of a (full-field) image: the entry of `band_names` whose glob prefix in `prefixes` the file
    name matches ('-????-' is widened to '-*-' so the MFS images match too). '?' if none matches."""
    for name, pre in zip(band_names, prefixes):
        if fnmatch.fnmatch(os.path.basename(fname), pre.replace('-????-', '-*-')):
            return name
    return '?'


def cutout_band_images(images, residuals, freqs, ra, dec, cutout_size, ref_image, special_name,
                       band_names, prefixes, band_of_image=None, freq_of_image=None,
                       correct_shift=True, max_shift=15, shift_correction_mode='chi2_shift'):
    """Cut every image (and its residual) around (ra, dec), aligned to the reference cutout `ref_image`.

    Wraps `t_cutout_2D_radec`; the shift-correction knobs are passed through (shift_correction_mode
    'chi2_shift', 'auto' or 'ensemble', or correct_shift=False). Fills `band_of_image` / `freq_of_image`
    (cutout basename -> band / frequency in Hz) when given. Returns (cutout images, cutout residuals)."""
    out_im, out_res = [], []
    for im, res, nu in zip(images, residuals, freqs):
        _, _, image_c = t_cutout_2D_radec(
            imagename=im, residualname=res,
            ra_f=ra, dec_f=dec,
            cutout_size=cutout_size,
            correct_shift=correct_shift, max_shift=max_shift,
            shift_correction_mode=shift_correction_mode,
            ref_cutout_image=ref_image,
            special_name=special_name,
        )
        out_im.append(image_c)
        out_res.append(image_c.replace('-image.cutout.', '-residual.cutout.')
                              .replace('-image-pb.cutout.', '-residual-pb.cutout.'))
        if band_of_image is not None:
            band_of_image[os.path.basename(image_c)] = band_of_file(im, band_names, prefixes)
        if freq_of_image is not None:
            freq_of_image[os.path.basename(image_c)] = float(nu)
    return out_im, out_res


# ---------------------------------------------------------------------------------------
# Fit quality (section 9)
# ---------------------------------------------------------------------------------------
def bound_report(params, einfo=None, tol=1e-3, near_sigma=2.0):
    """Every varying parameter with its window, where it sits in it, and why a stderr is missing.

    Columns:
      bound_frac : distance to the nearest bound as a fraction of the window. In and Rn windows are
                   multiplicative (In: seed x [0.01, 1e3] or [1, 1e4]), so for them it is measured in
                   log space (`bound_proximity`, the same rule morphen uses to hold parameters).
      at_bound   : 'min'/'max' when the value is ON the bound (bound_frac <= tol): it is a limit, not a
                   measurement, and morphen holds it fixed when computing the errors (stderr NaN).
      near       : 'min'/'max' when it is not on the bound but the bound is within near_sigma x stderr:
                   the value is fine, the confidence interval is cut by the bound (one-sided).
      held       : why morphen's correlated-noise errors (fit_errors='correlated', `einfo` =
                   smfr.result_mini.errors_corr) left the stderr NaN: 'at_bound', 'preset' (a preset
                   window, or the shape of a (sub)pixel component) or 'unconstrained' (error larger than
                   half the window). The other errors are conditional on these being fixed.
    """
    held_by = {}
    if einfo:
        for why in ('at_bound', 'preset', 'unconstrained'):
            for n in einfo.get(why, []) or []:
                held_by.setdefault(n, why)
    rows = []
    for k, p in params.items():
        if not p.vary:
            continue
        lo, hi, v = p.min, p.max, p.value
        name = k.split('_', 1)[-1] if k.startswith('f') else k
        side, frac = bound_proximity(
            v, lo, hi, log_ratio=10.0 if name in ('In', 'Rn') else np.inf)
        at = side if (side is not None and frac <= tol) else ''
        se = p.stderr if p.stderr is not None else np.nan
        near = ''
        if not at and side is not None and np.isfinite(se) and se > 0:
            dist = (v - lo) if side == 'min' else (hi - v)
            if dist <= near_sigma * se:
                near = side
        held = held_by.get(k, '')
        width = (hi - lo) if (np.isfinite(lo) and np.isfinite(hi)) else np.inf
        narrow = np.isfinite(width) and width <= 0.05 * max(abs(lo), abs(hi))
        if name == 'cg':
            note = 'boxiness, ±0.01 window: effectively fixed'
        elif held == 'preset' and name in ('ell', 'PA'):
            note = '(sub)pixel component: no measurable shape (held)'
        elif narrow:
            note = 'narrow preset window: effectively fixed'
        elif k == 's_a':
            note = 'scale of the background map (1 = residual added back as is)'
        elif name == 'ell' and at == 'max' and hi <= 0.1 + 1e-9:
            note = 'ell capped by force_circular (by design)'
        elif name == 'ell' and at == 'min' and lo == 0:
            note = 'ell = 0: circular (natural edge of the window)'
        elif at:
            note = 'AT BOUND: value is a limit, stderr meaningless'
        elif held == 'unconstrained':
            note = 'not constrained by the data (error > half its window)'
        elif near:
            note = f'bound within {near_sigma:g} stderr: interval is one-sided'
        else:
            note = ''
        rows.append(dict(param=k, value=v, stderr=p.stderr, min=lo, max=hi,
                         bound_frac=frac, at_bound=at, near=near, held=held, note=note))
    return pd.DataFrame(rows)


def fit_quality(smfr, input_data, ref_mask, mask_fit, show=True):
    """Fit diagnostics and plain-language warnings for one sersic_multifit_radio result.

    Returns (q, bt, msgs): the diagnostics dict, the bound_report table and the warning messages."""
    from astropy.stats import mad_std
    r, m = smfr.result_mini, smfr.models[0]
    rms = input_data.rms_res
    data = np.asarray(input_data.image_data_2D, dtype=float)
    res = np.asarray(m['best_residual_conv'], dtype=float)   # data - model, sky term added back
    mod = np.asarray(m['model_total_conv'], dtype=float)     # conv. components + s_a * bkg
    rm, fm = ref_mask.astype(bool), mask_fit.astype(bool)
    rf = smfr.results_fit.iloc[0]
    q = dict(success=bool(r.success), nfev=int(r.nfev), nvarys=int(r.nvarys),
             redchi_over_rms2=r.redchi / rms**2,
             res_rms_over_noise=mad_std(res[fm]) / rms,
             max_abs_res_sigma=np.nanmax(np.abs(res[rm])) / rms,
             model_over_data_refmask=np.nansum(mod[rm]) / np.nansum(data[rm]),
             s_a=r.params['s_a'].value if 's_a' in r.params else np.nan,
             S_data_mJy=rf.get('dec_S_total', np.nan), S_compact_mJy=rf.get('dec_S_compact', np.nan),
             S_diffuse_model_mJy=rf.get('dec_S_diffuse_model', np.nan),
             S_diffuse_data_mJy=rf.get('dec_S_diffuse_data', np.nan),
             diffuse_model_over_data=rf.get('dec_diffuse_model_to_data', np.nan),
             res_over_total=rf.get('dec_res_to_total', np.nan))
    bt = bound_report(r.params, getattr(r, 'errors_corr', None))
    msgs = []
    if not q['success']:
        msgs.append('the minimiser did not report success -> check the parameters and the seed')
    if q['res_rms_over_noise'] > 1.2:
        msgs.append(f"residual rms = {q['res_rms_over_noise']:.2f} x noise inside the fit mask -> "
                    "structure left unmodelled (add a component, or free a parameter)")
    if q['max_abs_res_sigma'] > 5:
        msgs.append(f"largest residual = {q['max_abs_res_sigma']:.1f} sigma inside ref_mask -> "
                    "an unmodelled feature (a knot, a jet, a misplaced component)")
    if abs(q['model_over_data_refmask'] - 1) > 0.05:
        msgs.append(f"model / data flux inside ref_mask = {q['model_over_data_refmask']:.3f} -> "
                    "the model does not conserve the flux")
    if np.isfinite(q['diffuse_model_over_data']) and abs(q['diffuse_model_over_data'] - 1) > 0.15:
        msgs.append(f"extended model / (data - compact) = {q['diffuse_model_over_data']:.2f} -> "
                    "the extended component(s) do not reproduce the diffuse emission")
    for _, b in bt[bt['note'].str.startswith('AT BOUND')].iterrows():
        msgs.append(f"{b['param']} = {b['value']:.4g} is at its {b['at_bound']} bound "
                    f"[{b['min']:.4g}, {b['max']:.4g}] -> it is a limit; widen the window or change the type")
    if show:
        display(pd.DataFrame([q]).T.rename(columns={0: 'value'}))
        display(bt)
        print('\n'.join(['WARNINGS:'] + ['  - ' + s for s in msgs]) if msgs else 'No warnings.')
    return q, bt, msgs


# ---------------------------------------------------------------------------------------
# Reseeding a lost compact component at the residual peak (fit2d `compact.reseed`)
# ---------------------------------------------------------------------------------------
def _reseed_psf(smfr, input_data, beam_px):
    """The PSF the fit used (`<image>_beampsf.fits`, written by run_image_fitting next to
    the fitted image), else a circular Gaussian of FWHM `beam_px`. Normalised to sum 1."""
    import os
    p = input_data.filename.replace('.fits', '_beampsf.fits')
    if os.path.exists(p):
        psf = _centre_psf_for_same(np.asarray(load_fits_data(p), dtype=float))
    else:
        s = beam_px / (2 * np.sqrt(2 * np.log(2)))
        h = int(np.ceil(5 * s))
        yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
        psf = np.exp(-(xx**2 + yy**2) / (2 * s**2))
    return psf / psf.sum()


def _reseed_unit_peak(P, i, Rn, psf):
    """Peak of the PSF-convolved component `i` for In = 1, at size `Rn` and the fitted shape."""
    from scipy.signal import fftconvolve
    h = int(max(psf.shape[0] // 2, np.ceil(8 * Rn), 8))
    yy, xx = np.mgrid[:2 * h + 1, :2 * h + 1].astype(float)
    g = lambda k, d: P[f'f{i}_{k}'].value if f'f{i}_{k}' in P else d
    m = sersic2D((xx, yy), h, h, g('PA', 0.0), g('ell', 0.0), g('n', 0.5), 1.0, Rn, g('cg', 0.0))
    return float(np.nanmax(fftconvolve(np.asarray(m, dtype=float), psf, mode='same')))


def compact_reseed_candidate(smfr, input_data, ref_mask, comp_ids=None, reseed_sigma=5.0,
                             lost_sigma=3.0, box_beams=1.0):
    """Look for a compact component that the fit lost, and build new starting parameters
    that put it on the strongest residual peak.

    Why: a compact component seeded on the peak of the diffuse emission, while the real
    compact source sits ~1-2 beams away, loses the competition for that peak to the
    extended component. Its In then collapses, and with it every position derivative
    (d model / d x0 is proportional to In), so it drifts onto noise and the real source
    stays in the residual. No local optimiser can recover from there.

    Trigger (all must hold):
      - the residual (data - model, sky term added back), in units of rms, peaks inside
        `ref_mask` at >= `reseed_sigma`, and the connected region >= reseed_sigma/2
        around that peak covers >= 0.25 beam (rejects single-pixel spikes; the image is
        beam-convolved, so this is already the point-source matched filter);
      - a compact component (in `comp_ids`) is lost: its convolved peak is below
        `lost_sigma` x rms, or it lies more than one beam FWHM from the residual peak
        and is fainter than that peak.

    The lost compact with the faintest convolved peak is moved:
      - x0, y0 -> the positive-weighted centroid of the residual within one beam radius
        of the peak, with bounds +/- `box_beams` beam FWHM around it;
      - Rn -> 0.3 beam FWHM (inside its bounds);
      - In -> such that its convolved peak equals the residual peak (only a starting
        value: once the position overlaps the source, In is a well-conditioned direction).
    Every other parameter keeps its fitted value.

    Returns a dict: `triggered` (bool), `reason`, the diagnostics, and `params` (a new
    lmfit.Parameters for `parameters_mini_init`, or None when not triggered).
    """
    import copy
    from scipy import ndimage
    P = smfr.result_mini.params
    rms = float(input_data.rms_res)
    beam = float(np.asarray(smfr.beam_size_px, dtype=float).ravel()[0])
    psf = _reseed_psf(smfr, input_data, beam)
    ids = [int(c) for c in (comp_ids if comp_ids is not None else smfr.comp_ids)]
    out = dict(triggered=False, reason='', params=None, comp=None, beam_px=beam, rms=rms)

    res = np.asarray(smfr.models[0]['best_residual_conv'], dtype=float)
    R = res / rms
    rm = ref_mask.astype(bool) & np.isfinite(R)
    if not rm.any():
        out['reason'] = 'empty ref_mask'
        return out
    Rm = np.where(rm, R, -np.inf)
    yp, xp = np.unravel_index(np.argmax(Rm), R.shape)
    out.update(peak_sigma=float(R[yp, xp]), peak_xy=(float(xp), float(yp)))
    if R[yp, xp] < reseed_sigma:
        out['reason'] = f'largest residual {R[yp, xp]:.1f} sigma < {reseed_sigma}'
        return out
    lab, _ = ndimage.label((R >= reseed_sigma / 2) & rm)
    area = float((lab == lab[yp, xp]).sum())
    beam_area = np.pi / (4 * np.log(2)) * beam**2
    out['peak_area_beams'] = area / beam_area
    if area < 0.25 * beam_area:
        out['reason'] = f'residual peak covers {area / beam_area:.2f} beam (< 0.25): a spike'
        return out

    yy, xx = np.mgrid[:R.shape[0], :R.shape[1]]
    w = np.clip(np.where(np.isfinite(R), R, 0), 0, None) * ((xx - xp)**2 + (yy - yp)**2 <= (beam / 2)**2)
    xc, yc = float((w * xx).sum() / w.sum()), float((w * yy).sum() / w.sum())
    out['new_xy'] = (xc, yc)

    cands = []
    for i in ids:
        if any(f'f{i}_{k}' not in P for k in ('x0', 'y0', 'In', 'Rn')):
            continue
        if not (P[f'f{i}_x0'].vary and P[f'f{i}_y0'].vary) or P[f'f{i}_x0'].expr or P[f'f{i}_y0'].expr:
            continue                          # fixed or tied position: not ours to move
        pk = P[f'f{i}_In'].value * _reseed_unit_peak(P, i, P[f'f{i}_Rn'].value, psf)
        d = float(np.hypot(P[f'f{i}_x0'].value - xc, P[f'f{i}_y0'].value - yc))
        lost = (pk < lost_sigma * rms) or (d > beam and pk < R[yp, xp] * rms)
        cands.append(dict(comp=i, peak_sigma=pk / rms, dist_beams=d / beam, lost=lost))
    out['compacts'] = cands
    lost = [c for c in cands if c['lost']]
    if not lost:
        out['reason'] = 'no lost compact component (all bright and near the residual peak)'
        return out
    c = min(lost, key=lambda c: c['peak_sigma'])
    i = c['comp']

    Pn = copy.deepcopy(P)
    half = box_beams * beam
    ny, nx = R.shape
    for k, v, n in (('x0', xc, nx), ('y0', yc, ny)):
        Pn[f'f{i}_{k}'].set(min=max(v - half, 0.0), max=min(v + half, n - 1.0))
        Pn[f'f{i}_{k}'].set(value=v)
    pr = Pn[f'f{i}_Rn']
    if pr.vary and not pr.expr:
        lo, hi = pr.min, pr.max
        rn = 0.3 * beam
        if np.isfinite(lo):
            rn = max(rn, lo * 1.05 if lo > 0 else lo + 0.05 * (hi - lo))
        if np.isfinite(hi):
            rn = min(rn, hi * 0.95 if hi > 0 else hi)
        pr.set(value=rn)
    pi = Pn[f'f{i}_In']
    if pi.vary and not pi.expr:
        In = float(res[yp, xp]) / _reseed_unit_peak(Pn, i, Pn[f'f{i}_Rn'].value, psf)
        lo = pi.min * 1.01 if np.isfinite(pi.min) else -np.inf
        hi = pi.max * 0.99 if np.isfinite(pi.max) else np.inf
        pi.set(value=float(np.clip(In, lo, hi)))
    out.update(triggered=True, comp=i, params=Pn, compact_peak_sigma_old=c['peak_sigma'],
               old_xy=(float(P[f'f{i}_x0'].value), float(P[f'f{i}_y0'].value)),
               In_old=float(P[f'f{i}_In'].value), In_seed=float(Pn[f'f{i}_In'].value),
               Rn_seed=float(Pn[f'f{i}_Rn'].value),
               reason=f'compact c{i} lost (peak {c["peak_sigma"]:.1f} sigma, '
                      f'{c["dist_beams"]:.1f} beam from a {R[yp, xp]:.1f} sigma residual peak)')
    return out


def compact_pedestal_seeds(data, rms, ref_mask, beam_px, sources_photometries, comp_ids,
                           seed_sigma=5.0, scale_beams=3.0, max_dist_beams=3.0):
    """Move the starting position of compact components onto compact knots that stand out
    above the diffuse emission (fit2d `compact.seed: pedestal`).

    Source extraction seeds a component on the peak of its region. With a bright diffuse
    host, that is the peak of the diffuse emission, and a compact source sitting a beam or
    two away is not where the compact component starts. Here:
      - pedestal = running median of the image over `scale_beams` beams (the
        `source_extraction._islands_knots` definition: a beam-sized knot covers ~1/8 of the
        window, so the median follows the diffuse emission and not the knot);
      - knots = local maxima (one-beam neighbourhood) of E = data - pedestal inside
        `ref_mask` with E >= `seed_sigma` x rms;
      - for each compact component, in `comp_ids` order, the most significant unused knot
        within `max_dist_beams` beam FWHM of its current seed becomes its new seed:
        `c{i}_x0c, c{i}_y0c` = the positive-weighted centroid of E within half a beam of
        the knot. The previous values are kept as `c{i}_x0c_peak`, `c{i}_y0c_peak`. Only
        the position moves: the intensity seed `c{i}_I50` is left as it is (see below).
    A component with no knot in range keeps its seed. The x0/y0 bounds of the fit are
    built around `c{i}_x0c` (+/- dr_fix), so they follow the new seed.

    `sources_photometries` is changed in place. Returns a list of per-component dicts.
    """
    from scipy import ndimage
    d = np.asarray(data, dtype=float)
    good = np.isfinite(d)
    dz = np.where(good, d, np.nanmedian(d))
    size = max(3, int(round(scale_beams * beam_px)) | 1)
    E = dz - ndimage.median_filter(dz, size=size, mode='nearest')
    nb = max(3, int(round(beam_px)) | 1)
    rm = ref_mask.astype(bool) & good
    peaks = (E == ndimage.maximum_filter(E, size=nb, mode='nearest')) & rm & (E >= seed_sigma * rms)
    ky, kx = np.nonzero(peaks)
    order = np.argsort(-E[ky, kx])
    knots = [(int(kx[j]), int(ky[j]), float(E[ky[j], kx[j]])) for j in order]
    yy, xx = np.mgrid[:d.shape[0], :d.shape[1]]
    used, out = set(), []
    sp = sources_photometries
    for c in comp_ids:
        i = int(c)
        kx0, ky0 = f'c{i}_x0c', f'c{i}_y0c'
        if kx0 not in sp or ky0 not in sp:
            continue
        x_old, y_old = float(sp[kx0]), float(sp[ky0])
        rec = dict(comp=i, old_xy=(x_old, y_old), moved=False)
        best = None
        for j, (x, y, e) in enumerate(knots):
            if j not in used and np.hypot(x - x_old, y - y_old) <= max_dist_beams * beam_px:
                best = j
                break                                   # knots are sorted by E
        if best is None:
            rec['reason'] = f'no knot >= {seed_sigma} sigma within {max_dist_beams} beams'
            out.append(rec)
            continue
        used.add(best)
        x, y, e = knots[best]
        w = np.clip(E, 0, None) * ((xx - x)**2 + (yy - y)**2 <= (beam_px / 2)**2)
        xc, yc = float((w * xx).sum() / w.sum()), float((w * yy).sum() / w.sum())
        sp[f'c{i}_x0c_peak'], sp[f'c{i}_y0c_peak'] = x_old, y_old
        sp[kx0], sp[ky0] = xc, yc
        # c{i}_I50 is deliberately NOT changed: components added from this region
        # (ids_to_add) take their In bounds from the parent's I50 at fit time, so
        # lowering it to the knot amplitude capped the extended component's In
        # below its true value (chi2 3-5x worse on the phase-4 mocks).
        rec.update(moved=True, new_xy=(xc, yc), knot_peak=e, knot_sigma=e / rms,
                   shift_beams=float(np.hypot(xc - x_old, yc - y_old) / beam_px))
        out.append(rec)
    return out


def reseed_accept(smfr_old, smfr_new, input_data, beam_px, min_dchi2=25.0):
    """Decide whether the reseeded fit is better.

    dchi2_eff = (chisqr_old - chisqr_new) / (rms^2 * acf_area): the drop of chi2 in units
    of the noise, divided by the area of the noise ACF so that beam-correlated pixels are
    not counted as independent (acf_area from the correlated-error info when present, else
    the beam ACF area pi/(4 ln2) * FWHM^2). Both fits use the same pixels and the same
    number of free parameters, so the chi2 values compare directly. lmfit's BIC treats every
    pixel as independent and overstates the difference by ~N/N_eff; it is reported only.

    Returns (accept, info)."""
    r0, r1 = smfr_old.result_mini, smfr_new.result_mini
    e = getattr(r0, 'errors_corr', None) or {}
    acf = float(e.get('acf_area', np.nan))
    if not np.isfinite(acf) or acf <= 0:
        acf = np.pi / (4 * np.log(2)) * beam_px**2
    rms = float(input_data.rms_res)
    norm = acf if getattr(smfr_old, 'use_weights', False) else rms**2 * acf
    d = (r0.chisqr - r1.chisqr) / norm
    info = dict(dchi2_eff=float(d), acf_area=acf, chisqr_old=float(r0.chisqr), chisqr_new=float(r1.chisqr),
                dbic_lmfit=float(r1.bic - r0.bic), min_dchi2=float(min_dchi2),
                success_new=bool(r1.success))
    return bool(r1.success and d > min_dchi2), info


# ---------------------------------------------------------------------------------------
# Components at arbitrary positions, and compact knots found in the residual
# (fit2d `knots:` / `model.extra_components`; complex sources such as Arp299-A)
# ---------------------------------------------------------------------------------------
# Default inline overrides of a knot: the radio point-like In floor is 1 x the seed, which would lock an
# overestimated seed (a knot must be free to fade); force_circular 0 freezes PA, ell and cg (an unresolved
# knot has no shape: those would only add degenerate parameters, and cost: each free parameter is one more
# residual call per Jacobian); dr_fix is set to 1 beam by add_components_at.
KNOT_DEFAULT_OVERRIDES = {'In_min_factor': 0.01, 'force_circular': 0.0}


def _pixel_position(pos, wcs):
    """(x, y) 0-based pixels from a pixel pair or an 'RA,Dec' string (sexagesimal, or '..deg')."""
    if isinstance(pos, str):
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        ra_s, dec_s = [t.strip() for t in pos.split(',')]
        if ':' in ra_s or 'h' in ra_s:
            c = SkyCoord(ra_s, dec_s, unit=(u.hourangle, u.deg))
        else:
            c = SkyCoord(ra_s.replace('deg', ''), dec_s.replace('deg', ''), unit=(u.deg, u.deg))
        x, y = wcs.all_world2pix(c.ra.deg, c.dec.deg, 0)
        return float(x), float(y)
    return float(pos[0]), float(pos[1])


def _celestial_wcs(filename):
    from astropy.wcs import WCS
    from astropy.io import fits
    return WCS(fits.getheader(filename)).celestial


def _region_of(SE, x, y):
    """Detected region containing pixel (x, y) (1-indexed), else the region whose mask is nearest."""
    masks = getattr(SE, 'masks', None)
    n = int(getattr(SE, 'n_IDs', 0) or 0)
    if masks is None or n == 0:
        return 1
    ix, iy = int(round(x)), int(round(y))
    best, dbest = 1, np.inf
    for k in range(n):
        mk = np.asarray(masks[k], dtype=bool)
        if 0 <= iy < mk.shape[0] and 0 <= ix < mk.shape[1] and mk[iy, ix]:
            return k + 1
        yy, xx = np.nonzero(mk)
        if len(xx):
            d = np.min((xx - x)**2 + (yy - y)**2)
            if d < dbest:
                best, dbest = k + 1, d
    return best


def add_components_at(SE, positions, input_data, ctype='point-like', role='knot', overrides=None,
                      amplitudes=None, beam_px=None, psf=None):
    """Append model components at given positions, not tied to a detected region's seeds.

    `ids_to_add` clones a detected region and nests the new component's bounds inside it; this places
    each component where asked instead. Returns a NEW source_extraction object (deep copy; `SE` is not
    modified) with components c<ncomps+1>... appended:
      positions  : [(x, y) pixels, or 'RA,Dec' strings]
      ctype      : component type (preset) of every new component, e.g. 'point-like', 'gaussian'
      role       : label written to c<k>_role (e.g. 'knot'); carried to the component tables
      overrides  : inline overrides of every new component (merged over KNOT_DEFAULT_OVERRIDES and a
                   dr_fix of 1 beam), e.g. {'fix_max_value_Rn': 2.0}
      amplitudes : peak amplitude [image units] above the current model at each position (e.g. the
                   residual peak); None -> the image value there. Converted to the In seed through the
                   PSF response of the component (so a point source starts at the right flux).
    Each new component keeps `c<k>_parent` = the detected region that contains it (for the per-region
    tables) and `c<k>_free_bounds = True`, so its bounds are not nested in that region's seeds."""
    import copy as _copy
    SE2 = _copy.deepcopy(SE)
    sp = SE2.sources_photometries
    wcs = _celestial_wcs(input_data.filename)
    data = np.asarray(input_data.image_data_2D, dtype=float)
    if beam_px is None:
        beam_px = float(np.asarray(get_beam_size_px(input_data.filename), dtype=float).ravel()[0])
    if psf is None:
        psf = _reseed_psf(None, input_data, beam_px)
    ov_all = dict(KNOT_DEFAULT_OVERRIDES)
    ov_all['dr_fix'] = float(beam_px)
    ov_all.update(overrides or {})
    types = list(sp.get('component_types') or [sp.get(f'c{i}_type') for i in range(1, sp['ncomps'] + 1)])
    cov = dict(sp.get('component_overrides') or {})
    new_ids = []
    for j, pos in enumerate(positions):
        x, y = _pixel_position(pos, wcs)
        parent = _region_of(SE2, x, y)
        sp = add_extra_component(sp, copy_from_id=parent, component_type=ctype, image_shape=data.shape,
                                 radius_scale_factor=1.0, intensity_scale_factor=1.0, verbose=False)
        k = int(sp['ncomps'])          # add_extra_component appended c<k> and set ncomps = k
        R50 = 1.0 if ctype == 'point-like' else max(0.5, 0.3 * beam_px)
        if amplitudes is not None:
            amp = float(amplitudes[j])
        else:
            amp = float(data[int(round(y)), int(round(x))])
        amp = max(amp, 1e-12)
        sp.update({f'c{k}_x0c': x, f'c{k}_y0c': y, f'c{k}_R50': R50,
                   f'c{k}_I50': amp / _reseed_unit_peak({}, k, R50, psf),
                   f'c{k}_PA': 0.0, f'c{k}_q': 1.0, f'c{k}_type': ctype,
                   f'c{k}_parent': parent, f'c{k}_free_bounds': True, f'c{k}_role': role})
        types.append(ctype)
        cov[k] = dict(ov_all)
        new_ids.append(k)
    sp['component_types'] = types
    sp['component_overrides'] = cov
    SE2.sources_photometries = sp
    SE2.n_components = int(sp['ncomps'])
    if hasattr(SE2, 'component_types'):
        SE2.component_types = types
    SE2.added_ids = list(getattr(SE, 'added_ids', [])) + new_ids
    return SE2, new_ids


def find_residual_peaks(smfr, input_data, ref_mask, avoid_xy=(), sigma=5.0, min_sep_beams=1.0,
                        exclude_beams=1.0, existing_xy=(), beam_px=None):
    """Significant local maxima of the fit residual (data - model, sky term added back) inside ref_mask.

    A peak must be >= sigma x rms (input_data.rms_res), farther than exclude_beams x beam FWHM from every
    position in `avoid_xy` (the compact components, e.g. nuclei: their residual is usually their own shape
    mismatch), and >= min_sep_beams x FWHM from stronger peaks and from `existing_xy` (knots already in the
    model). Returns a DataFrame sorted by significance: x, y (beam-radius centroid), x_pk, y_pk, peak, sigma,
    ra, dec, d_avoid_beams (distance to the nearest avoided position)."""
    from scipy import ndimage as ndi
    if beam_px is None:
        beam_px = float(np.asarray(get_beam_size_px(input_data.filename), dtype=float).ravel()[0])
    rms = float(input_data.rms_res)
    res = np.asarray(smfr.models[0]['best_residual_conv'], dtype=float)
    rm = np.asarray(ref_mask, dtype=bool)
    size = max(3, int(round(beam_px)) | 1)
    r = np.where(rm, res, -np.inf)
    pk = (r == ndi.maximum_filter(r, size=size)) & rm & (res >= sigma * rms)
    yy, xx = np.nonzero(pk)
    order = np.argsort(-res[yy, xx])
    avoid = np.asarray(list(avoid_xy), dtype=float).reshape(-1, 2)
    taken = [tuple(p) for p in np.asarray(list(existing_xy), dtype=float).reshape(-1, 2)]
    wcs = _celestial_wcs(input_data.filename)
    gy, gx = np.mgrid[:res.shape[0], :res.shape[1]]
    rows = []
    for i in order:
        x, y = float(xx[i]), float(yy[i])
        d_av = (np.min(np.hypot(avoid[:, 0] - x, avoid[:, 1] - y)) / beam_px) if len(avoid) else np.inf
        if d_av < exclude_beams:
            continue
        if any(np.hypot(px - x, py - y) < min_sep_beams * beam_px for px, py in taken):
            continue
        w = np.where((np.hypot(gx - x, gy - y) <= 0.5 * beam_px) & rm, np.clip(res, 0, None), 0.0)
        xc, yc = (float((w * gx).sum() / w.sum()), float((w * gy).sum() / w.sum())) if w.sum() > 0 else (x, y)
        ra, dec = wcs.all_pix2world(xc, yc, 0)
        rows.append(dict(x=xc, y=yc, x_pk=x, y_pk=y, peak=float(res[yy[i], xx[i]]),
                         sigma=float(res[yy[i], xx[i]] / rms), ra=float(ra), dec=float(dec),
                         d_avoid_beams=float(d_av)))
        taken.append((x, y))
    return pd.DataFrame(rows, columns=['x', 'y', 'x_pk', 'y_pk', 'peak', 'sigma', 'ra', 'dec', 'd_avoid_beams'])


def _knot_significance(result, k):
    """S / sigma_S of knot k's flux. For a Gaussian (n = 0.5) or point-like knot S is proportional to
    In * Rn^2 (its shape is held round), so (sigma_S / S)^2 = (sigma_In/In)^2 + 4 (sigma_Rn/Rn)^2
    + 4 cov(In, Rn) / (In Rn), from the fit's correlated covariance (result.errors_corr['cov']) when present.
    With Rn held (point-like: preset) it is In / sigma_In. Without a covariance: In / stderr(In).
    A NaN error on an In at its lower bound counts as 0."""
    P = result.params if hasattr(result, 'params') else result
    pI, pR = P[f'f{k}_In'], P.get(f'f{k}_Rn')
    In = float(pI.value)
    e = getattr(result, 'errors_corr', None) or {}
    names = list(e.get('names', []))
    C = np.asarray(e.get('cov', []), dtype=float)
    if C.ndim == 2 and f'f{k}_In' in names and In > 0:
        i = names.index(f'f{k}_In')
        var = C[i, i] / In**2
        if np.isfinite(var) and var > 0:
            if pR is not None and f'f{k}_Rn' in names:
                j = names.index(f'f{k}_Rn')
                Rn = float(pR.value)
                if np.isfinite(C[j, j]) and Rn > 0:
                    var = var + 4 * C[j, j] / Rn**2 + 4 * C[i, j] / (In * Rn)
            if var > 0:
                return float(1.0 / np.sqrt(var))
    if pI.stderr is None or not np.isfinite(pI.stderr) or pI.stderr <= 0:
        return 0.0 if (pI.min is not None and pI.value <= pI.min * 1.0001) else np.nan
    return float(pI.value / pI.stderr)


def layout_params(SE, fit_kw=None, default_component_type=None, observation_type='radio'):
    """The lmfit Parameters (seed values, with bounds) that sersic_multifit_radio would build for the
    components of SE, without fitting: build_fit_control_maps + construct_model_parameters, as the driver
    and do_fit2D do. The sky term s_a gets its prior inside do_fit2D (it depends on the image), so take it
    from a previous fit of the same image."""
    sp = SE.sources_photometries
    n = int(SE.n_components)
    fk = dict(fit_kw or {})
    dct = default_component_type or fk.get('default_component_type') or DEFAULT_COMPONENT_TYPE
    overrides = {k: fk[k] for k in PRESET_FIT_KEYS if fk.get(k) is not None}
    maps = build_fit_control_maps(sp, n, overrides=overrides, default_component_type=dct)
    kw = {k: maps[k] for k in PRESET_FIT_KEYS if k in maps}
    with quiet():
        _, params = construct_model_parameters(n_components=n, init_constraints=sp,
                                               observation_type=observation_type, constrained=True,
                                               init_params=0.25, final_params=4.0, **kw)
    return params


def warm_start_params(SE_new, smfr_prev, id_map, fit_kw=None):
    """Starting Parameters for refitting SE_new: its own bounds and seeds (layout_params), with each
    component that already existed in the previous fit (id_map: {old ID: new ID}) starting at its fitted
    values, clipped into its window; s_a is copied. Returns (params, None), or (None, reason) when an
    existing parameter's bounds differ from the previous fit's (then use a cold start)."""
    P = layout_params(SE_new, fit_kw, default_component_type=getattr(smfr_prev, 'default_component_type', None))
    Pp = smfr_prev.result_mini.params
    for old, new in id_map.items():
        for suf in ('x0', 'y0', 'PA', 'ell', 'n', 'In', 'Rn', 'cg'):
            a, b = Pp.get(f'f{old}_{suf}'), P.get(f'f{new}_{suf}')
            if a is None or b is None:
                continue
            if a.vary != b.vary or not (np.isclose(a.min, b.min) and np.isclose(a.max, b.max)):
                return None, (f"f{new}_{suf} bounds [{b.min:.4g}, {b.max:.4g}] differ from the previous fit's "
                              f"[{a.min:.4g}, {a.max:.4g}]")
            b.value = float(np.clip(a.value, b.min, b.max))
    if 's_a' in Pp and 's_a' in P:
        a = Pp['s_a']
        P['s_a'].set(value=a.value, min=a.min, max=a.max, vary=a.vary)
    return P, None


def add_residual_knots(input_data, SE, smfr, comp_ids, fit_kw, ref_mask, mask_fit, sigma=5.0, keep_sigma=3.0,
                       per_iter=8, max_iter=5, max_knots=40, knot_type='point-like', knot_overrides=None,
                       exclude_beams=1.0, min_sep_beams=1.0, min_dchi2=25.0, knots_compact=True,
                       fit_fn=None, verbose=1):
    """Add compact knots at significant residual peaks and refit, until the residual has none left.

    For sources such as Arp299-A: nuclei + diffuse emission, with compact sources (e.g. supernovae)
    underneath that are not separate detected regions. Each iteration:
      1. find residual peaks (find_residual_peaks: >= sigma x rms inside ref_mask, >= exclude_beams from the
         compact components in `comp_ids`, >= min_sep_beams apart and from the knots already added);
      2. add the `per_iter` strongest as `knot_type` components (add_components_at; In seeded from the
         residual peak, x0/y0 window +/- 1 beam unless knot_overrides sets dr_fix);
      3. refit (cold start from the seeds; the seeds of existing components are never changed, so their
         bounds stay as they were);
      4. keep the batch only if dchi2_eff (reseed_accept: chi2 drop / (rms^2 x noise-ACF area)) exceeds
         min_dchi2 + 2 x (number of free parameters added) -- otherwise stop with the previous model;
    Stops when no peak is left, at max_iter / max_knots, or when a batch is rejected; then the knots with
    S/sigma_S < keep_sigma (flux significance, _knot_significance) are dropped and the model refitted once. The cost of one fit grows
    ~N_components^2, so a larger per_iter means fewer (but bigger) refits.

    fit_kw    : the keyword arguments of the reference sersic_multifit_radio call (as in the notebooks);
                its comp_ids, mask and mask_for_fit are replaced here.
    knots_compact : knots join comp_ids (diffuse = data - compact - knots); False -> they are fitted but
                counted with the extended emission.
    fit_fn    : optional fit_fn(SE, comp_ids, init) -> sersic_multifit_radio result (fit2d passes its own);
                default: morphen.sersic_multifit_radio(input_data, SE, bkg_map=residual,
                parameters_mini_init=init, ...).
    Every refit starts from the previous fit (existing components at their fitted values, new knots at their
    seeds; warm_start_params), with the same bounds; a cold start from the seeds is used only if the bounds do
    not match (with a note). From the seeds, a refit with many components can end in a worse minimum than the
    model it extends (Arp299-A: chi2 3x worse).
    verbose   : 0 silent, 1 one line per iteration, 2 also morphen's own output.

    Returns dict(SE, smfr, comp_ids, knot_ids, knots (DataFrame), history (DataFrame), stop_reason)."""
    if fit_fn is None:
        import morphen as _mp

        def fit_fn(SE_, cids_, init=None):
            kw = dict(fit_kw)
            kw.update(comp_ids=list(cids_), mask=ref_mask, mask_for_fit=mask_fit)
            kw.pop('verbose', None)
            # The knot refits use the reference fit's template: fit_kw['bkg_map'] when the reference call
            # passed one (e.g. 'none' / 'residual'), else the CLEAN residual, as before (2026-12-16).
            bkg = kw.pop('bkg_map', None)
            if bkg is None:
                bkg = input_data.residual_data_2D.copy()
            return _mp.sersic_multifit_radio(input_data, SE_, bkg_map=bkg,
                                             parameters_mini_init=init, verbose=0, **kw)

    def _fit(SE_, cids_, prev=None, id_map=None):
        init = None
        if prev is not None:
            init, why = warm_start_params(SE_, prev, id_map, fit_kw)
            if init is None and verbose:
                print(f"  knots: warm start not possible ({why}); cold start")
        ctx = contextlib.nullcontext() if verbose >= 2 else quiet()
        with ctx:
            out = fit_fn(SE_, cids_, init)
        if verbose < 2:
            plt.close('all')
        return out

    beam_px = float(np.asarray(get_beam_size_px(input_data.filename), dtype=float).ravel()[0])
    psf = _reseed_psf(smfr, input_data, beam_px)
    rms = float(input_data.rms_res)
    base_ids = [str(c) for c in comp_ids]
    P0 = smfr.result_mini.params
    avoid = [(P0[f'f{c}_x0'].value, P0[f'f{c}_y0'].value) for c in base_ids if f'f{c}_x0' in P0]
    cur_SE, cur_smfr, knot_ids, born = SE, smfr, [], {}
    history, stop = [], 'max_iter'

    def _state(smfr_, tag, it, n_add=0, info=None):
        r = smfr_.models[0]['best_residual_conv']
        rm = np.asarray(ref_mask, dtype=bool)
        from astropy.stats import mad_std
        history.append(dict(iteration=it, step=tag, n_knots=len(knot_ids), n_added=n_add,
                            chisqr=float(smfr_.result_mini.chisqr), nvarys=int(smfr_.result_mini.nvarys),
                            dchi2_eff=(info or {}).get('dchi2_eff', np.nan),
                            max_res_sigma=float(np.nanmax(np.abs(np.asarray(r)[rm])) / rms),
                            res_rms_over_noise=float(mad_std(np.asarray(r)[np.asarray(mask_fit, bool)]) / rms)))
        if verbose:
            h = history[-1]
            print(f"  knots it {it} {tag:8s}: {h['n_knots']:2d} knots (+{n_add}), max |res| = "
                  f"{h['max_res_sigma']:.1f} sigma, res rms/noise = {h['res_rms_over_noise']:.2f}"
                  + (f", dchi2_eff = {h['dchi2_eff']:.0f}" if np.isfinite(h['dchi2_eff']) else ''))

    def _cids(kids):
        return base_ids + ([str(k) for k in kids] if knots_compact else [])

    _state(cur_smfr, 'start', 0)
    on_disk_is_current = True     # the products the fit writes next to the image belong to cur_smfr
    for it in range(1, max_iter + 1):
        P = cur_smfr.result_mini.params
        existing = [(P[f'f{k}_x0'].value, P[f'f{k}_y0'].value) for k in knot_ids]
        peaks = find_residual_peaks(cur_smfr, input_data, ref_mask, avoid_xy=avoid, sigma=sigma,
                                    min_sep_beams=min_sep_beams, exclude_beams=exclude_beams,
                                    existing_xy=existing, beam_px=beam_px)
        n_add = min(per_iter, len(peaks), max_knots - len(knot_ids))
        if n_add <= 0:
            stop = 'no residual peak left' if len(peaks) == 0 else 'max_knots'
            break
        # a rejected batch is retried once with its stronger half before the search stops
        retried = False
        while True:
            pk = peaks.iloc[:n_add]
            SE_try, new = add_components_at(cur_SE, list(zip(pk['x'], pk['y'])), input_data, ctype=knot_type,
                                            role='knot', overrides=knot_overrides, amplitudes=pk['peak'].values,
                                            beam_px=beam_px, psf=psf)
            n_prev = int(cur_SE.n_components)
            smfr_try = _fit(SE_try, _cids(knot_ids + new), cur_smfr, {i: i for i in range(1, n_prev + 1)})
            on_disk_is_current = False
            dvar = int(smfr_try.result_mini.nvarys) - int(cur_smfr.result_mini.nvarys)
            ok, info = reseed_accept(cur_smfr, smfr_try, input_data, beam_px,
                                     min_dchi2=min_dchi2 + 2 * max(dvar, 0))
            if ok or n_add == 1 or retried:
                break
            if verbose:
                print(f"  knots it {it}: batch of {n_add} rejected (dchi2_eff = {info['dchi2_eff']:.0f} <= "
                      f"{info['min_dchi2']:.0f}); retrying with the strongest {(n_add + 1) // 2}")
            n_add = (n_add + 1) // 2
            retried = True
        if not ok:
            stop = (f"batch of iteration {it} rejected (dchi2_eff = {info['dchi2_eff']:.0f} <= "
                    f"{info['min_dchi2']:.0f})")
            break
        for k, (_, row) in zip(new, pk.iterrows()):
            born[k] = dict(iteration=it, det_x=row['x'], det_y=row['y'], det_sigma=row['sigma'],
                           d_nucleus_beams=row['d_avoid_beams'])
        knot_ids = knot_ids + new
        cur_SE, cur_smfr = SE_try, smfr_try
        on_disk_is_current = True
        _state(cur_smfr, 'added', it, n_add, info)

    # prune the knots the fit does not support, once at the end (each refit costs ~N_components^2)
    if knot_ids:
        weak = [k for k in knot_ids if not (_knot_significance(cur_smfr.result_mini, k) >= keep_sigma)]
        if weak:
            n_old = int(cur_SE.n_components)
            keep_old = [i for i in range(1, n_old + 1) if i not in set(weak)]
            id_map = {old: new for new, old in enumerate(keep_old, start=1)}
            prev = cur_smfr
            cur_SE = remove_components(cur_SE, weak)
            knot_ids, born = _renumber_after_removal(knot_ids, born, weak)
            cur_smfr = _fit(cur_SE, _cids(knot_ids), prev, id_map)
            on_disk_is_current = True
            _state(cur_smfr, 'pruned', it)
            if verbose:
                print(f"  knots: removed {len(weak)} below {keep_sigma} sigma")

    if not on_disk_is_current:
        # the last fit run was a rejected batch: redo the kept model (same seeds -> same result) so the
        # files written next to the image (model, residual, component maps) describe the returned fit
        cur_smfr = _fit(cur_SE, _cids(knot_ids), cur_smfr, {i: i for i in range(1, int(cur_SE.n_components) + 1)})
        _state(cur_smfr, 'final', it)
    P = cur_smfr.result_mini.params
    sp = cur_SE.sources_photometries
    wcs = _celestial_wcs(input_data.filename)
    rows = []
    for k in knot_ids:
        x, y = P[f'f{k}_x0'].value, P[f'f{k}_y0'].value
        ra, dec = wcs.all_pix2world(x, y, 0)
        se = lambda n: (P[n].stderr if P[n].stderr is not None else np.nan)
        rows.append(dict(comp_ID=k, comp=f'c{k}', type=sp.get(f'c{k}_type'), region=sp.get(f'c{k}_parent'),
                         x0=x, x0_err=se(f'f{k}_x0'), y0=y, y0_err=se(f'f{k}_y0'), ra=float(ra), dec=float(dec),
                         In=P[f'f{k}_In'].value, In_err=se(f'f{k}_In'),
                         snr=_knot_significance(cur_smfr.result_mini, k),
                         Rn_px=P[f'f{k}_Rn'].value, **born.get(k, {})))
    knots = pd.DataFrame(rows)
    if verbose:
        print(f"  knots: {len(knot_ids)} kept; stop: {stop}")
    return dict(SE=cur_SE, smfr=cur_smfr, comp_ids=_cids(knot_ids), knot_ids=knot_ids, knots=knots,
                history=pd.DataFrame(history), stop_reason=stop)


def remove_components(SE, ids):
    """New source_extraction object without the given ADDED components (by 1-indexed ID); the components
    after them are renumbered down (c<k>_* keys, component_types, component_overrides)."""
    import copy as _copy
    SE2 = _copy.deepcopy(SE)
    sp = SE2.sources_photometries
    n = int(sp['ncomps'])
    drop = sorted({int(i) for i in ids})
    if any(i <= int(getattr(SE, 'n_IDs', 0) or 0) for i in drop):
        raise ValueError('remove_components: only added components can be removed')
    keep = [i for i in range(1, n + 1) if i not in drop]
    old = {i: {k.split('_', 1)[1]: v for k, v in sp.items()
               if k.startswith(f'c{i}_') and k[1:].split('_')[0] == str(i)} for i in range(1, n + 1)}
    for i in range(1, n + 1):
        for suf in old[i]:
            sp.pop(f'c{i}_{suf}', None)
    types = list(sp.get('component_types') or [])
    cov = dict(sp.get('component_overrides') or {})
    new_types, new_cov = [], {}
    for new_i, i in enumerate(keep, start=1):
        for suf, v in old[i].items():
            sp[f'c{new_i}_{suf}'] = v
        if types:
            new_types.append(types[i - 1])
        if i in cov:
            new_cov[new_i] = cov[i]
    sp['ncomps'] = len(keep)
    sp['component_types'] = new_types
    sp['component_overrides'] = new_cov
    SE2.sources_photometries = sp
    SE2.n_components = len(keep)
    if hasattr(SE2, 'component_types'):
        SE2.component_types = new_types
    return SE2


def _renumber_after_removal(knot_ids, born, removed):
    """Knot IDs and their records after remove_components(removed)."""
    removed = sorted(int(i) for i in removed)
    shift = lambda k: k - sum(1 for r in removed if r < k)
    keep = [k for k in knot_ids if k not in removed]
    return [shift(k) for k in keep], {shift(k): born[k] for k in keep if k in born}


def knots_band_seed(params, knot_ids, pos_window_px=2.0, In_floor=None, values_from=None):
    """Seed for refitting other images (bands) with the knots of a reference fit: a copy of the reference
    parameters with each knot's x0/y0 limited to +/- pos_window_px around its reference value (0 -> fixed)
    and its In free down to In_floor, so a knot that is faint or blended in a band fades instead of moving.
    In_floor=None -> 1e-3 x the knot's reference In (far below the noise for any kept knot). Keep the floor
    POSITIVE: the In window [floor, max] must stay multiplicative so that `fit_covariance_correlated`
    (`bound_proximity`) measures the distance to it in log space. With a floor of 0 the window is linear,
    In/max ~ 1e-4 reads as 'at the min bound', and every knot In loses its error (stderr NaN).
    Pass the result as `parameters_mini_init` (with the same SE and comp_ids as the reference fit).

    values_from : optional lmfit Parameters of an already fitted image (e.g. a band's MFS fit). The
        windows stay those built from `params` (the reference: knot positions within pos_window_px of it);
        the starting VALUES are taken from `values_from`, clipped into those windows. Use it to seed a band's
        sub-bands from that band's MFS fit: on the Arp299-A uv-matched C sub-bands this reached the same
        minimum (chi2 equal or lower, fluxes median 0.2%) in 4.3x fewer evaluations than starting from the
        det-hr reference, whose intensities are ~(beam ratio)^2 too low for the larger beam (2026-12-16).
        None (default): the reference values, as before."""
    P = params.copy()
    for k in knot_ids:
        for ax in ('x0', 'y0'):
            p = P[f'f{k}_{ax}']
            if pos_window_px and pos_window_px > 0:
                v = p.value
                p.set(min=v - pos_window_px, max=v + pos_window_px, vary=True)
            else:
                p.set(vary=False)
        pI = P[f'f{k}_In']
        pI.set(min=1e-3 * abs(pI.value) if In_floor is None else In_floor)
    if values_from is not None:
        for n, p in P.items():
            if p.vary and n in values_from:
                p.set(value=float(np.clip(values_from[n].value, p.min, p.max)))
    return P


# ---------------------------------------------------------------------------------------
# One tidy row per model component / diffuse measurement per image (sections 10-15)
# ---------------------------------------------------------------------------------------
def flux_calibration_fraction():
    """morphen's default flux-calibration (systematic) fraction: the `systematic_error_fraction`
    default of `compute_image_properties` (0.05), read from its signature so that there is one
    source of truth. It is the term already in S_err / total_flux_error, peak_error and every T_b
    error; S_total_err uses the same."""
    import inspect
    try:
        return float(inspect.signature(compute_image_properties)
                     .parameters['systematic_error_fraction'].default)
    except Exception:
        return 0.05


def with_calibration(S, err_stat, frac=None):
    """sqrt(err_stat^2 + (frac*S)^2), frac = flux_calibration_fraction() by default. NaN-safe:
    a NaN statistical error gives the calibration term alone."""
    f = flux_calibration_fraction() if frac is None else float(frac)
    S = float(S)
    e = float(err_stat) if np.isfinite(err_stat) else 0.0
    return float(np.sqrt(e ** 2 + (f * S) ** 2)) if np.isfinite(S) else np.nan


def component_total_fluxes(smf, beam_area_px=1.0):
    """Total flux of every fitted component: the full deconvolved, sky-free model, summed over the frame.

    S_total_i = sum(_sersic_component_image(params, i)) / beam_area_px (beam_area_px = 1 for images in
    per-pixel units, e.g. optical; the beam area in pixels for radio Jy/beam, giving Jy). The error is
    the delta-method propagation of the fit covariance (`_flux_cov_general`: errors_corr['cov'] when
    present, else LMFIT's). This is the quantity to compare with a truth TOTAL flux; the region flux
    `S` of the radio rows is the model inside the analysis region only (a large host loses ~10%).
    The image builder is the Sersic one (`_sersic_component_image`); a new profile family needs its
    builder there, as the fit itself does.

    Returns {component index (1-based): (S_total, S_total_err, method)}; {} on failure."""
    try:
        P = smf.result_mini.params
        shape = np.shape(smf.input_data.image_data_2D)
        xy = np.meshgrid(np.arange(shape[1]), np.arange(shape[0]))
        n = int(smf.SE.n_components)
        ba = float(beam_area_px) if (beam_area_px and np.isfinite(beam_area_px)) else 1.0
        covS, method = _flux_cov_general(smf)
        out = {}
        for i in range(1, n + 1):
            S = float(np.nansum(_sersic_component_image(P, i, xy, None, 'CPU'))) / ba
            e = (float(np.sqrt(max(covS[i - 1, i - 1], 0.0))) / ba
                 if covS is not None else np.nan)
            out[i] = (S, e, method)
        return out
    except Exception as ex:
        print(f'  !!>> component_total_fluxes failed ({type(ex).__name__}: {ex})')
        return {}


def component_rows(smfr, decomp, input_data, band, freq_hz):
    """Flatten sersic_multifit_radio + decompose_emission into one row per model component.

    Units: fluxes in Jy, sizes in px / pc / arcsec as named, T_b in K (rest frame).

    Two fluxes (2026-12-16):
      S, S_err        the convolved component inside the analysis region (morphen's decomposition
                      `Snu`, used for T_b, SFR and surface brightness). Compare with the truth
                      integrated over the same region.
      S_total, S_total_err, S_total_err_stat, S_total_err_method, S_total_cal_frac
                      the full deconvolved, sky-free model summed over the frame
                      (`component_total_fluxes`). S_total_err = S_total_err_stat (fit covariance,
                      delta method) (+) S_total_cal_frac * S_total, the same calibration term as
                      S_err (`flux_calibration_fraction`, 0.05). For mocks (perfect calibration) use
                      S_total_err_stat. Compare S_total with truth TOTALS. On the case-b mocks the region held ~91% of a host's flux: S/truth-total
                      was 0.93 while S/truth-in-region was 1.00 and S_total/truth-total 0.98.
      S_region_frac   S / S_total."""
    dt = decomp.decomp_table
    P = smfr.result_mini.params
    sp = smfr.SE.sources_photometries
    cprops = smfr.components_conv_props
    rows = []
    for cid in sorted(dt['comp_ID'].unique()):
        cid = int(cid)
        dd = dt[(dt['comp_ID'] == cid) & (dt['domain'] == 'deconv')].iloc[0]
        dc = dt[(dt['comp_ID'] == cid) & (dt['domain'] == 'conv')].iloc[0]
        cp = cprops.loc[f'model_c_conv_{cid}_props']
        Rn = P[f'f{cid}_Rn']
        stderr = lambda k: (P[k].stderr if P[k].stderr is not None else np.nan)
        parent = int(sp.get(f'c{cid}_parent', cid) or cid)
        rows.append(dict(
            image=os.path.basename(input_data.filename), band=band, freq=freq_hz, comp_ID=cid,
            comp=f'c{cid}', kind='component', type=sp.get(f'c{cid}_type', '?'), parent=parent, region=parent,
            is_compact=bool(dd['is_compact']),
            S=dc['Snu'], S_err=dc['Snu_err'], S_d=dd['Snu_d'],
            peak=cp['peak_of_flux'], rms=input_data.rms_res, bmaj=cp['bmajor'], bmin=cp['bminor'],
            Rn_px=Rn.value, Rn_px_err=stderr(f'f{cid}_Rn'), Rn_min=Rn.min, Rn_max=Rn.max,
            n=P[f'f{cid}_n'].value, n_min=P[f'f{cid}_n'].min, n_max=P[f'f{cid}_n'].max,
            ell=P[f'f{cid}_ell'].value, PA=P[f'f{cid}_PA'].value,
            x0=P[f'f{cid}_x0'].value, y0=P[f'f{cid}_y0'].value,
            Rn_pc=dd['Rn'], fwhm_maj_asec=dd['theta_Rn_maj_asec'], fwhm_min_asec=dd['theta_Rn_min_asec'],
            fwhm_asec=dd['theta_Rn_asec'], fwhm_pc=dd['theta_Rn_pc'],
            R50_d_pc=dd['R50_d'], R50_d_pc_err=dd['R50_d_err'], R95_d_pc=dd['R95_d'],
            R50_conv_pc=dc['R50'], R95_conv_pc=dc['R95'],
            Tb_Rn=dd['Tb_Rn'], Tb_Rn_err=dd['Tb_Rn_err'], Tb_R50=dd['Tb_R50'], Tb_R50_err=dd['Tb_R50_err']))
        # morphen's own size limits (decompose_emission, fit_errors='correlated'; radio_utils.size_limit_flags:
        # preset > unresolved (theta < Olim) > unconstrained (sigma/R > 0.5) > measured) and the T_b lower
        # limits that go with them. Additive (2026-12-16); NaN/None when absent (e.g. fit_errors='white').
        _g = lambda key, default=np.nan: dd[key] if key in dd.index else default
        rows[-1].update(
            R95_d_pc_err=_g('R95_d_err'),
            Rn_size_flag=_g('Rn_size_flag', None), R50_size_flag=_g('R50_size_flag', None),
            R95_size_flag=_g('R95_size_flag', None),
            Tb_Rn_lim=_g('Tb_Rn_lim'), Tb_R50_lim=_g('Tb_R50_lim'),
            theta_lim_maj_asec=_g('theta_lim_maj_asec'), theta_lim_min_asec=_g('theta_lim_min_asec'))
    # `S_mask_fallback` only when some component never reached sigma_mask*rms (its S was measured
    # on the background-free model inside its own footprint), so tables of ordinary fits keep
    # their columns.
    if 'mask_fallback' in cprops.columns and cprops['mask_fallback'].eq(True).any():
        for r in rows:
            r['S_mask_fallback'] = bool(cprops.loc[f"model_c_conv_{r['comp_ID']}_props",
                                                   'mask_fallback'] == True)
    # `role` only when some component carries one (knots from add_components_at), so tables of
    # ordinary fits keep their columns.
    if any(sp.get(f'c{r["comp_ID"]}_role') for r in rows):
        for r in rows:
            r['role'] = sp.get(f"c{r['comp_ID']}_role") or ('compact' if r['is_compact'] else 'extended')
    # Total model flux (additive columns; S and S_err are unchanged). Jy/beam -> Jy with the beam
    # area in pixels.
    try:
        _ba = float(beam_area2(input_data.filename))
    except Exception:
        _ba = np.nan
    _tot = component_total_fluxes(smfr, beam_area_px=_ba) if np.isfinite(_ba) else {}
    _f = flux_calibration_fraction()
    for r in rows:
        S_t, e_t, m_t = _tot.get(int(r['comp_ID']), (np.nan, np.nan, 'none'))
        # S_total_err: statistical (fit covariance) + the same calibration term as S_err;
        # S_total_err_stat: statistical only (use it for mocks, which have perfect calibration).
        r['S_total'], r['S_total_err_stat'], r['S_total_err_method'] = S_t, e_t, m_t
        r['S_total_err'] = with_calibration(S_t, e_t, _f)
        r['S_total_cal_frac'] = _f
        r['S_region_frac'] = (r['S'] / S_t) if (np.isfinite(S_t) and S_t != 0) else np.nan
    return rows


def n_regions_of(smfr):
    """Number of detected regions (parent IDs) of a fit."""
    t = smfr.decomp_table
    return int(t.loc[t['kind'] == 'region_data', 'region_ID'].nunique())


def diffuse_rows(smfr, input_data, band, freq_hz, pc_per_arcsec):
    """data - compact rows, measured non-parametrically (sections 10-15).

    The image is data minus the fitted compact components only: it keeps the image's own noise and CLEAN
    residual exactly once, and whatever the extended components fail to describe.
      `diffuse`      : the whole source, inside ref_mask (morphen's `diffuse_sum` conv row);
      `diffuse_r<k>` : the same image inside the aperture of detected region k (`region_diffuse` rows);
                       only with 2+ regions (with one region it is the same as `diffuse`).
    Sizes are measured on the image (R50_conv_pc, R95_conv_pc) and beam-deconvolved (fwhm_*); T_b comes from
    that deconvolved size (`Tb_size`) and from the peak (`Tb_peak`). Fit-only columns (Rn, n, ell, ...) are NaN.
    `pc_per_arcsec` converts the FWHM to pc (`pixsize_to_pc(z=z, cell_size=1.0)`)."""
    t = smfr.decomp_table
    picks = [('diffuse', 0, t[(t['kind'] == 'diffuse_sum') & (t['domain'] == 'conv')])]
    reg = t[t['kind'] == 'region_diffuse']
    if reg['region_ID'].nunique() > 1:
        picks += [(f'diffuse_r{int(k)}', int(k), reg[reg['region_ID'] == k])
                  for k in sorted(reg['region_ID'].unique())]
    rows = []
    for name, region, sel in picks:
        if not len(sel):
            continue
        r = sel.iloc[0]
        g = lambda key: r[key] if key in r.index else np.nan
        fmaj, fmin = g('fwhm_deconv_major'), g('fwhm_deconv_minor')
        fwhm = np.sqrt(fmaj * fmin) if (np.isfinite(fmaj) and np.isfinite(fmin)) else np.nan
        rms_ = g('local_rms')
        rows.append(dict(
            image=os.path.basename(input_data.filename), band=band, freq=freq_hz, comp_ID=0,
            comp=name, kind='diffuse', type='data - compact', parent=region, region=region,
            is_compact=False, has_compact=(r['has_compact'] if region else None),
            S=g('total_flux_mask'), S_err=g('total_flux_error'), S_d=np.nan,
            peak=g('peak_of_flux'), rms=rms_ if np.isfinite(rms_) else input_data.rms_res,
            bmaj=g('bmajor'), bmin=g('bminor'),
            Rn_px=np.nan, Rn_px_err=np.nan, Rn_min=np.nan, Rn_max=np.nan, n=np.nan, ell=np.nan,
            fwhm_maj_asec=fmaj, fwhm_min_asec=fmin, fwhm_asec=fwhm, fwhm_pc=fwhm * pc_per_arcsec,
            resolved=g('resolved_major'),
            R50_conv_pc=g('C50radii_pc'), R95_conv_pc=g('C95radii_pc'),
            Tb_size=g('Tb_size'), Tb_size_err=g('Tb_size_err'), Tb_size_flag=g('Tb_size_flag'),
            Tb_peak=g('Tb_peak'), Tb_peak_err=g('Tb_peak_err'),
            area_completeness=g('region_area_completeness'), overlap_fraction=g('region_overlap_fraction')))
    return rows


def region_summary(smfr, rows):
    """One row per detected region (use with 2+ regions): the data in the region aperture, the model
    components that belong to the region (parent = region), and the region's data - compact. Fluxes in Jy.

    A component's S is the flux of the WHOLE component (inside ref_mask); the region values are measured
    inside the region aperture. If a component spreads into a neighbouring region, the region-wise
    model / data ratio is only approximate."""
    t = smfr.decomp_table
    rd = t[t['kind'] == 'region_data'].drop_duplicates('region_ID').set_index('region_ID')
    rdf = t[t['kind'] == 'region_diffuse'].drop_duplicates('region_ID').set_index('region_ID')
    comps = rows[rows['kind'] == 'component']
    out = []
    for k in sorted(rd.index):
        c = comps[comps['region'] == k]
        out.append(dict(
            region=int(k), components=', '.join(c['comp']) or '--', has_compact=bool(c['is_compact'].any()),
            S_data=rd.loc[k, 'total_flux_mask'], S_data_err=rd.loc[k, 'total_flux_error'],
            S_compact=c.loc[c['is_compact'], 'S'].sum(), S_ext_model=c.loc[~c['is_compact'], 'S'].sum(),
            S_diffuse_data=rdf.loc[k, 'total_flux_mask'] if k in rdf.index else np.nan,
            area_completeness=rd.loc[k, 'region_area_completeness'],
            overlap_fraction=rd.loc[k, 'region_overlap_fraction']))
    out = pd.DataFrame(out)
    if len(out):
        out['model_over_data'] = (out['S_compact'] + out['S_ext_model']) / out['S_data']
        out['ext_model_over_diffuse'] = out['S_ext_model'] / out['S_diffuse_data']
    return out


def show_region_summary(reg, title=''):
    """Print a region_summary table in mJy."""
    if not len(reg):
        return
    mjy = ['S_data', 'S_data_err', 'S_compact', 'S_ext_model', 'S_diffuse_data']
    print(title + '  (fluxes in mJy)')
    display(reg.assign(**{c: reg[c] * 1e3 for c in mjy}).round(3))


def add_tb_flags(df, tol=0.01):
    """Classify every T_b_Rn as a measurement or a limit.

    theta_lim = Olim(beam, SNR) is the smallest Gaussian FWHM distinguishable from a point source
    at this S/N (Lobanov 2005). Flags:
      preset_size : the radius window is narrow by construction (point-like: Rn in [0.98, 1] px), so the
                    size, and therefore T_b, is an ASSUMPTION, not a measurement;
      lower_limit : Rn at its lower bound, or FWHM < theta_lim  -> size is an upper limit, T_b a lower limit
                    (quoted at theta_lim: `Tb_lim`);
      upper_limit : Rn at its upper bound  -> size capped, T_b may be overestimated;
      measured    : otherwise.
    `n!=0.5` is appended when the Sérsic index is not Gaussian: the T_b constant assumes a Gaussian.
    Diffuse (data - compact) rows get 'np: ' + morphen's Tb_size_flag (non-parametric size)."""
    out = df.copy()
    snr = out['peak'] / out['rms']
    out['snr'] = snr
    out['theta_lim_maj'] = Olim(out['bmaj'], snr)
    out['theta_lim_min'] = Olim(out['bmin'], snr)
    flags, tb_lim = [], []
    for _, r in out.iterrows():
        if _row_kind(r) != 'component':
            # diffuse (data - compact) rows: no fitted size; morphen's own flag for T_b from the
            # non-parametric, beam-deconvolved size (Tb_size)
            flags.append('np: ' + str(r.get('Tb_size_flag', '--')))
            tb_lim.append(np.nan)
            continue
        width = r['Rn_max'] - r['Rn_min']
        if width <= 0.05 * r['Rn_max']:
            f = 'preset_size'
        elif (r['Rn_px'] - r['Rn_min'] <= tol * width) or (r['fwhm_maj_asec'] < r['theta_lim_maj']):
            f = 'lower_limit'
        elif r['Rn_max'] - r['Rn_px'] <= tol * width:
            f = 'upper_limit'
        else:
            f = 'measured'
        if abs(r['n'] - 0.5) > 0.05:
            f += ' (n!=0.5)'
        flags.append(f)
        # Lower limit quoted at theta_lim (T_b ~ 1/(theta_maj theta_min)) -- only where the size IS an
        # upper limit; for a measured or preset size there is no limit to quote.
        s_fit = r['fwhm_maj_asec'] * r['fwhm_min_asec']
        s_lim = r['theta_lim_maj'] * r['theta_lim_min']
        if f.startswith('lower_limit') and s_lim > 0:
            tb_lim.append(r['Tb_Rn'] * s_fit / max(s_lim, s_fit))
        else:
            tb_lim.append(np.nan)
    out['Tb_flag'], out['Tb_lim'] = flags, tb_lim
    return out


# ---------------------------------------------------------------------------------------
# Spectral luminosity (section 15) -- same relation as the image-analysis template
# ---------------------------------------------------------------------------------------
def add_luminosity(df, z, alpha_tag='all', alpha_default=-0.8):
    """L_nu = 4 pi D_L^2 S_nu (1+z)^-(1+alpha) [W/Hz], alpha = `sed_<tag>_(mcmc_)alpha` of the row's
    component (alpha_default if not fitted). Error from the flux error only."""
    out = df.copy()
    D_L_m = luminosity_distance_cosmo(z) * 3.0857e22
    L, eL, a_used = [], [], []
    for _, r in out.iterrows():
        a = sed_alpha(r, alpha_tag)[0]
        a = alpha_default if not np.isfinite(a) else a
        f = 4 * np.pi * D_L_m**2 * (1 + z) ** (-(1 + a)) * 1e-26        # Jy -> W m^-2 Hz^-1
        L.append(r['S'] * f); eL.append(r['S_err'] * f); a_used.append(a)
    out['L_nu_W_Hz'], out['L_nu_W_Hz_err'], out['L_nu_alpha'] = L, eL, a_used
    return out


# ---------------------------------------------------------------------------------------
# Summary (section 16)
# ---------------------------------------------------------------------------------------
def decomposition_summary(df, alpha_tags):
    """Three compact tables per component (and diffuse measurement) x MFS band; returns the numeric table.

    Rows: model components, then the data - compact (`diffuse`) rows, then `model` (sum of components).
    T_b: from the fitted size (Tb_Rn) for components, from the non-parametric deconvolved size (Tb_size)
    for the diffuse rows."""
    order = {'component': 0, 'diffuse': 1, 'model': 2}
    d = df.assign(kind=[_row_kind(r) for _, r in df.iterrows()])
    d = (d.assign(_o=d['kind'].map(order).fillna(3)).sort_values(['_o', 'comp', 'freq'])
         .drop(columns='_o'))
    tA, tB, tC = PrettyTable(), PrettyTable(), PrettyTable()
    tA.field_names = ['comp', 'type', 'band', 'nu [GHz]', 'S [mJy]', 'S_total [mJy]', 'S/S_tot', 'T_b [K]',
                      'T_b from', 'Tb flag', 'size flag', 'Tb_R50 [K]', 'log L_nu [W/Hz]']
    tB.field_names = ['comp', 'band', 'Rn [px]', 'FWHM ["]', 'FWHM [pc]', 'theta_lim ["]', 'R50_d [pc]',
                      'R50_conv [pc]', 'n', 'ell']
    tC.field_names = ['comp'] + [f'alpha_{t}' for t in alpha_tags]
    for _, r in d.iterrows():
        logL = (f"{np.log10(r['L_nu_W_Hz']):.2f}" if np.isfinite(r.get('L_nu_W_Hz', np.nan))
                and r['L_nu_W_Hz'] > 0 else '--')
        flag = r['Tb_flag'] if isinstance(r.get('Tb_flag'), str) else '--'
        if r['kind'] == 'diffuse':
            tb, etb, tb_from = r.get('Tb_size', np.nan), r.get('Tb_size_err', np.nan), 'np size'
        elif r['kind'] == 'component':
            tb, etb, tb_from = r['Tb_Rn'], r['Tb_Rn_err'], 'fit Rn'
        else:
            tb, etb, tb_from, flag = np.nan, np.nan, '--', '--'
        # S_total: the full model (components); size flag: morphen's size_limit_flags of Rn (components)
        S_t = r.get('S_total', np.nan)
        S_t = S_t if r['kind'] == 'component' and S_t is not None and np.isfinite(S_t) else np.nan
        sflag = r.get('Rn_size_flag') if r['kind'] == 'component' else None
        sflag = sflag if isinstance(sflag, str) else '--'
        tA.add_row([r['comp'], r['type'], r['band'], f"{r['freq']/1e9:.2f}",
                    fmt_pm(r['S'] * 1e3, r['S_err'] * 1e3),
                    fmt_pm(S_t * 1e3, r.get('S_total_err', np.nan) * 1e3),
                    fmt_pm(r['frac_total'], None, '.2f'),
                    fmt_pm(tb, etb, '.3g'), tb_from, flag, sflag,
                    fmt_pm(r['Tb_R50'], r['Tb_R50_err'], '.3g'), logL])
        if r['kind'] == 'model':                      # a sum has no size or shape
            continue
        tB.add_row([r['comp'], r['band'], fmt_pm(r['Rn_px'], None, '.2f'), fmt_pm(r['fwhm_asec'], None, '.4f'),
                    fmt_pm(r['fwhm_pc'], None, '.1f'), fmt_pm(r['theta_lim_maj'], None, '.4f'),
                    fmt_pm(r['R50_d_pc'], r['R50_d_pc_err'], '.1f'), fmt_pm(r['R50_conv_pc'], None, '.1f'),
                    fmt_pm(r['n'], None, '.2f'), fmt_pm(r['ell'], None, '.2f')])
    for comp, g in d.groupby('comp', sort=False):
        r0 = g.iloc[0]
        tC.add_row([comp] + [(f"{a:.2f} +{hi:.2f}/-{lo:.2f}" if np.isfinite(a) else '--')
                             for a, lo, hi in (sed_alpha(r0, t) for t in alpha_tags)])
    print('Flux density, brightness temperature and luminosity (MFS images)'); print(tA)
    print('\nIntrinsic sizes and shape (components: fitted; diffuse: measured, beam-deconvolved FWHM)'); print(tB)
    print('\nSpectral indices (S ~ nu^alpha, from the sub-band fits)'); print(tC)
    return d


# =======================================================================================
# Helpers of the documented image-analysis (non-parametric) notebooks
# (paradigm_III/image_analysis/*/..._template_image_analysis_morphen_v1.0_documented.ipynb).
# They read structural_morphology tables (one row per component x image, `comp_ID` 0 = whole
# region, with a 'band' column). Moved out of the notebooks on 2026-12-16 (were quality_report,
# add_luminosity and source_summary there); fix them here, then reload_libs().
# =======================================================================================
def morpho_quality_report(df, snr_min=5.0, compl_min=0.8):
    """Table of the diagnostics that decide whether a measurement can be trusted, plus plain-language
    warnings (section 11). `df` is a structural_morphology table with a 'band' column."""
    d = df.copy()
    d['local_snr'] = d['peak_of_flux'] / d['local_rms']
    cols = [c for c in ['comp_ID', 'band', 'local_snr', 'peak_snr_noise',
                        'flux_levels_completeness', 'subregions_area_completeness',
                        'subregions_flux_completeness', 'flag_subcomponent',
                        'convex_error_flag', 'peak_annulus_flag', 'local_rms_from',
                        'C50radii_err_method', 'Tb_size_flag'] if c in d]
    display(d[cols].round(3))
    msgs = []
    for _, r in d.iterrows():
        tag = (f"comp {'whole' if r['comp_ID'] == 0 else int(r['comp_ID'])} "
               f"[{r['band']} {r['freq']/1e9:.2f} GHz]")
        if not np.isfinite(r['local_snr']) or r['local_snr'] < snr_min:
            msgs.append(f"{tag}: local SNR = {r['local_snr']:.1f} < {snr_min:g} -> faint/undetected: "
                        "use the flux as an upper limit, sizes and shape are unreliable")
        flc = r.get('flux_levels_completeness', np.nan)
        if np.isfinite(flc) and flc < compl_min:
            msgs.append(f"{tag}: growth curve holds only {100*flc:.0f}% of the mask flux -> sizes are "
                        "normalised to a truncated total (see last_level, section 6)")
        if r.get('flag_subcomponent', 0) == 1:
            msgs.append(f"{tag}: the component mask needed the fallback path (lower sigma) -> inspect it")
        if r.get('convex_error_flag', False) in (True, 1):
            msgs.append(f"{tag}: convex-hull shape fit failed -> q/PA fall back to image moments")
    for img, g in d.groupby('#imagename', sort=False):         # one image at a time
        whole = g.loc[g['comp_ID'] == 0, 'total_flux_mask']
        comps = g.loc[g['comp_ID'] > 0, 'total_flux_mask']
        if len(comps) and len(whole) and whole.iloc[0] > 0:
            ratio = comps.sum() / whole.iloc[0]
            print(f"[{g['band'].iloc[0]} {g['freq'].iloc[0]/1e9:.2f} GHz] "
                  f"sum(components) / whole = {ratio:.2f}")
            if ratio < compl_min:
                msgs.append(f"[{img}]: components hold only {100*ratio:.0f}% of the whole-region flux "
                            "-> diffuse emission not assigned to any component (raise "
                            "iterations_subregions or report the whole region)")
    print('\n'.join(['WARNINGS:'] + ['  - ' + m for m in msgs]) if msgs else 'No warnings.')


def morpho_add_luminosity(df, z, alpha_tag='all', alpha_default=-0.8):
    """Rest-frame spectral luminosity at the observed frequency of each structural_morphology row,
        L_nu = 4 pi D_L^2 S_nu (1+z)^-(1+alpha)          [W/Hz]
    with D_L from luminosity_distance_cosmo (same cosmology as pixsize_to_pc), S_nu = total_flux_mask and
    alpha the region's fitted spectral index `sed_<alpha_tag>_(mcmc_)alpha` (alpha_default if not fitted).
    The error includes the flux error only (the K-correction term is tiny at z ~ 0.04).
    (The decomposition notebooks use `add_luminosity`, which reads the `S` column of their rows.)"""
    out = df.copy()
    D_L_m = luminosity_distance_cosmo(z) * 3.0857e22               # Mpc -> m
    L, eL, a_used = [], [], []
    for _, r in out.iterrows():
        a = sed_alpha(r, alpha_tag)[0]
        a = alpha_default if not np.isfinite(a) else a
        k = r['flux_conversion'] if 'flux_conversion' in r and np.isfinite(r['flux_conversion']) else 1e3
        S = r['total_flux_mask'] * k * 1e-29                        # mJy -> W m^-2 Hz^-1
        eS = r['total_flux_error'] * k * 1e-29
        f = 4 * np.pi * D_L_m**2 * (1 + z) ** (-(1 + a))
        L.append(S * f); eL.append(eS * f); a_used.append(a)
    out['L_nu_W_Hz'], out['L_nu_W_Hz_err'], out['L_nu_alpha'] = L, eL, a_used
    return out


def morpho_summary(df, alpha_tags, pc_per_arcsec):
    """Print three compact tables (flux/T_b/L_nu, sizes/shape, spectral indices) and return one numeric
    DataFrame with everything (values and errors) for saving. One row per component and MFS band.

    Uses the T_b / deconvolved-size columns of compute_image_properties and L_nu from
    morpho_add_luminosity. Since 2026-12-16 also: Tb_lim / Tb_lim_from (the tightest T_b lower limit:
    'size' when resolved, max(peak, size) for a lower_limit, 'peak' when unresolved), theta_lim_* and
    lobanov_* (the Lobanov resolvability test that, with the 2 sigma deconvolution test, decides
    resolved_*), C50theta_dec (circularised deconvolved FWHM) and C50radii_err_method (bootstrap / fit /
    floor). `pc_per_arcsec` = pixsize_to_pc(z=z, cell_size=1.0)."""
    d = df.sort_values(['comp_ID', 'freq'])
    lab = lambda c: 'whole' if c == 0 else str(int(c))
    tA, tB, tC = PrettyTable(), PrettyTable(), PrettyTable()
    tA.field_names = ['comp', 'band', 'nu [GHz]', 'S_tot [mJy]', 'S_peak [mJy/bm]',
                      'rms_loc [uJy/bm]', 'SNR_loc', 'Tb_peak [K]', 'Tb_size [K]', 'Tb_size flag',
                      'Tb_lim [K] (from)', 'log L_nu [W/Hz]']
    tB.field_names = ['comp', 'band', 'a50 ["]', 'b50 ["]', 'a95 ["]', 'b95 ["]', 'q_eff',
                      'PA [deg EoN]', 'FWHM_d maj [pc]', 'FWHM_d min [pc]', 'theta_lim maj [pc]']
    tC.field_names = ['comp'] + [f'alpha_{t}' for t in alpha_tags]
    rows = []
    for _, r in d.iterrows():
        k = r['flux_conversion'] if 'flux_conversion' in r and np.isfinite(r['flux_conversion']) else 1e3
        cs = r['cell_size']
        snr = r['peak_of_flux'] / r['local_rms']
        e_snr = r['peak_error'] / r['local_rms']
        row = {'comp_ID': int(r['comp_ID']), 'band': r['band'], 'freq_GHz': r['freq'] / 1e9,
               'S_tot_mJy': r['total_flux_mask'] * k, 'S_tot_mJy_err': r['total_flux_error'] * k,
               'S_peak_mJy_bm': r['peak_of_flux'] * k, 'S_peak_mJy_bm_err': r['peak_error'] * k,
               'local_rms_uJy_bm': r['local_rms'] * k * 1e3, 'local_snr': snr, 'local_snr_err': e_snr,
               'bmaj_arcsec': r['bmajor'], 'bmin_arcsec': r['bminor'], 'beam_pa': r['beam_pa']}
        for s in ['C50radii_major', 'C50radii_minor', 'C95radii_major', 'C95radii_minor', 'C50radii', 'C95radii']:
            row[f'{s}_arcsec'] = r[s] * cs
            row[f'{s}_arcsec_err'] = r[f'{s}_err'] * cs
            row[f'{s}_pc'] = r[s] * cs * pc_per_arcsec
            row[f'{s}_pc_err'] = r[f'{s}_err'] * cs * pc_per_arcsec
        for c in ['q_eff', 'sigma_q_eff', 'PA_EoN', 'PA_EoN_err',
                  'fwhm_deconv_major', 'fwhm_deconv_major_err', 'fwhm_deconv_minor', 'fwhm_deconv_minor_err',
                  'resolved_major', 'resolved_minor', 'Tb_peak', 'Tb_peak_err', 'Tb_size', 'Tb_size_err',
                  'Tb_size_flag', 'Tb_lim', 'Tb_lim_from', 'theta_lim_major', 'theta_lim_minor',
                  'lobanov_major', 'lobanov_minor', 'C50radii_err_method',
                  'Tb_z', 'L_nu_W_Hz', 'L_nu_W_Hz_err', 'L_nu_alpha',
                  'flux_levels_completeness', 'subregions_flux_completeness']:
            row[c] = r.get(c, np.nan)
        for ax_ in ['major', 'minor']:                                 # arcsec -> pc
            row[f'fwhm_deconv_{ax_}_pc'] = row[f'fwhm_deconv_{ax_}'] * pc_per_arcsec
            row[f'fwhm_deconv_{ax_}_pc_err'] = row[f'fwhm_deconv_{ax_}_err'] * pc_per_arcsec
            row[f'theta_lim_{ax_}_pc'] = (row[f'theta_lim_{ax_}'] * pc_per_arcsec
                                          if pd.notna(row[f'theta_lim_{ax_}']) else np.nan)
        # circularised deconvolved FWHM (C50theta_dec is in px)
        for c in ['C50theta_dec', 'C50theta_dec_err']:
            v = r.get(c, np.nan)
            row[f'{c}_pc'] = v * cs * pc_per_arcsec if pd.notna(v) else np.nan
        for t in alpha_tags:
            row[f'alpha_{t}'], row[f'alpha_{t}_err_lo'], row[f'alpha_{t}_err_hi'] = sed_alpha(r, t)
        rows.append(row)

        dmaj, dmin = [(fmt_pm(row[f'fwhm_deconv_{a}_pc'], row[f'fwhm_deconv_{a}_pc_err'], '.1f')
                       if row[f'resolved_{a}'] in (True, 1) else
                       (f"< {row[f'fwhm_deconv_{a}_pc']:.1f}" if np.isfinite(row[f'fwhm_deconv_{a}_pc']) else '--'))
                      for a in ('major', 'minor')]
        logL = (f"{np.log10(row['L_nu_W_Hz']):.2f}"
                if np.isfinite(row['L_nu_W_Hz']) and row['L_nu_W_Hz'] > 0 else '--')
        tlim = (f"> {row['Tb_lim']:.3g} ({row['Tb_lim_from']})"
                if pd.notna(row['Tb_lim']) else '--')
        tA.add_row([lab(r['comp_ID']), r['band'], f"{row['freq_GHz']:.2f}",
                    fmt_pm(row['S_tot_mJy'], row['S_tot_mJy_err']),
                    fmt_pm(row['S_peak_mJy_bm'], row['S_peak_mJy_bm_err']),
                    f"{row['local_rms_uJy_bm']:.1f}", fmt_pm(snr, e_snr, '.1f'),
                    fmt_pm(row['Tb_peak'], row['Tb_peak_err'], '.3g'),
                    fmt_pm(row['Tb_size'], row['Tb_size_err'], '.3g'), row['Tb_size_flag'], tlim, logL])
        tB.add_row([lab(r['comp_ID']), r['band'],
                    fmt_pm(row['C50radii_major_arcsec'], row['C50radii_major_arcsec_err'], '.4f'),
                    fmt_pm(row['C50radii_minor_arcsec'], row['C50radii_minor_arcsec_err'], '.4f'),
                    fmt_pm(row['C95radii_major_arcsec'], row['C95radii_major_arcsec_err'], '.4f'),
                    fmt_pm(row['C95radii_minor_arcsec'], row['C95radii_minor_arcsec_err'], '.4f'),
                    fmt_pm(row['q_eff'], row['sigma_q_eff'], '.2f'),
                    fmt_pm(row['PA_EoN'], row['PA_EoN_err'], '.0f'), dmaj, dmin,
                    fmt_pm(row['theta_lim_major_pc'], None, '.1f')])
    out = pd.DataFrame(rows)
    for cid, g in out.groupby('comp_ID'):
        r0 = g.iloc[0]
        tC.add_row([lab(cid)] + [
            (f"{r0[f'alpha_{t}']:.2f} +{r0[f'alpha_{t}_err_hi']:.2f}/-{r0[f'alpha_{t}_err_lo']:.2f}"
             if np.isfinite(r0[f'alpha_{t}']) else '--') for t in alpha_tags])
    print('Flux, noise, brightness temperature and luminosity'); print(tA)
    print('\nSizes (convolved, semi-axes) and shape; FWHM_d = beam-deconvolved, "<" = upper limit;'
          ' theta_lim = Lobanov resolvability limit'); print(tB)
    print('\nSpectral indices (S ~ nu^alpha, total flux)'); print(tC)
    return out


# ---------------------------------------------------------------------------------------
# fit2d (command-line 2D fitting): rows / quality of the general (optical) driver,
# per-component bound flags for both drivers. Contract: ROW_COLUMNS in fit2d.py.
# ---------------------------------------------------------------------------------------
def bound_flags_by_component(bt):
    """Group a `bound_report` table per component.

    Returns {comp_id (int): {'at_bound': 'Rn;n', 'held': '...', 'near': '...'}}: the short
    parameter names (`f2_Rn` -> 'Rn') of that component with a non-empty entry in the column,
    ';'-joined ('' when none). Parameters not of the form f<i>_<name> (s_a) are left out.
    Every component that has at least one varying parameter in `bt` gets an entry."""
    out = {}
    if bt is None or not len(bt):
        return out
    for _, b in bt.iterrows():
        m = re.match(r'^f(\d+)_(.+)$', str(b['param']))
        if not m:
            continue
        d = out.setdefault(int(m.group(1)), {'at_bound': [], 'held': [], 'near': []})
        for key in d:
            v = b.get(key, '')
            if isinstance(v, str) and v:
                d[key].append(m.group(2))
    return {cid: {k: ';'.join(v) for k, v in d.items()} for cid, d in out.items()}


def _general_noise(input_data):
    """The scalar noise sersic_multifit_general uses for its plots: rms_res, else rms_img."""
    rms = getattr(input_data, 'rms_res', None)
    if rms is None:
        rms = getattr(input_data, 'rms_img', None)
    return float(rms) if rms is not None else np.nan


def _general_component_images(smfg):
    """Sky-free model images of every component of a sersic_multifit_general fit.

    Returns (deconv, conv, sky_conv, psf_raw): dicts {i: 2D array} of the deconvolved and the
    PSF-convolved Sersic of component i, rebuilt from smfg.result_mini.params with morphen's own
    `_sersic_component_image` and the PSF exactly as do_fit2D loads it (`_initialize_psf_data`,
    not renormalised), and sky_conv = model_total_conv - sum(conv): the fitted sky term s_a*B
    as the minimiser saw it.

    Why rebuilt and not read from model_dict: every model_dict['model_c<i>'] / ['model_c<i>_conv']
    (and the saved component FITS) carries a full copy of the fitted sky. model_c<i> - deconv_bkg
    and model_c<i>_conv - conv_bkg are exact (since 2026-12-13; before, with is_bkg_map_conv=False on
    GPU, conv_bkg was convolved once more than the sky the components carry)."""
    P = smfg.result_mini.params
    n = int(smfg.SE.n_components)
    data = np.asarray(smfg.input_data.image_data_2D, dtype=float)
    xy = np.meshgrid(np.arange(data.shape[1]), np.arange(data.shape[0]))
    psf_raw = None
    if smfg.input_data.psfname is not None:
        _, _, psf_raw = _initialize_psf_data(smfg.input_data.psfname, 'CPU')
    deconv, conv = {}, {}
    for i in range(1, n + 1):
        deconv[i] = _sersic_component_image(P, i, xy, None, smfg.convolution_mode)
        conv[i] = (_sersic_component_image(P, i, xy, psf_raw, smfg.convolution_mode)
                   if psf_raw is not None else deconv[i])
    sky_conv = np.asarray(smfg.model_dict['model_total_conv'], dtype=float) - sum(conv.values())
    return deconv, conv, sky_conv, psf_raw


def _component_sizes(img_file, comp_img, mask, rms, dilation_size, last_level=1.5,
                     sigma_mask=5.0, iterations=2):
    """R50/R95 (and the props dict) of one noiseless model image, morphen's definition.

    Same recipe as `compute_model_properties` (the radio components_conv/deconv_props): the
    aperture is `model_component_mask` (the component above sigma_mask*rms, dilated, falling
    back to `mask`) times `mask`, and the growth curve stops at last_level*rms. Cheap settings:
    no Petrosian, no convex-shape bootstrap (n_boot_shape=0), no figures."""
    mc = np.asarray(model_component_mask(comp_img, rms=rms, mask_region=mask, sigma_mask=sigma_mask,
                                         dilation_size=dilation_size, iterations=iterations,
                                         PLOT=False), dtype=bool)
    if mask is not None:
        mc = mc & np.asarray(mask, dtype=bool)
    try:
        out = compute_image_properties(img_file, residual=None, data_2D=comp_img,
                                       mask=mask, mask_component=mc, rms=rms,
                                       last_level=last_level, sigma_mask=sigma_mask,
                                       dilation_size=dilation_size, iterations=iterations,
                                       apply_mask=False, do_petro=False, n_boot_shape=0, n_boot_size=0,
                                       show_figure=False, SAVE=False, flux_units='any',
                                       verbose=0)
        return out[-1]
    except Exception as e:
        print(f'  !!>> component size measurement failed ({type(e).__name__}: {e})')
        return {}


def _flux_cov_general(smfg, rel_step=1e-3):
    """Covariance of the deconvolved component fluxes, propagated linearly from the fit covariance.

    S_i = sum of the rebuilt deconvolved Sersic image of component i (`_sersic_component_image`,
    CPU). J = dS/dp by central differences (step rel_step x the parameter's stderr, one-sided at
    a bound), cov(S) = J C J^T, C = result_mini.errors_corr['cov'] when fit_errors='correlated'
    produced one (held parameters, NaN on the diagonal, are left out), else LMFIT's
    result_mini.covar. Returns (cov_S (n x n, component order 1..n) or None, method) with
    method 'errors_corr_delta', 'lmfit_covar_delta' or 'none'.

    Linear on purpose: In and Rn are almost perfectly anti-correlated (|rho| ~ 0.9999 on a single
    Sersic) and their stderrs are often comparable to the values, so Monte-Carlo draws from the
    Gaussian covariance, clipped at the bounds, land far from the best fit and give a skewed,
    several-times-too-large flux scatter; the flux itself, the direction the data constrain, is
    well determined and the delta method measures exactly that."""
    r = smfg.result_mini
    einfo = getattr(r, 'errors_corr', None)
    if einfo and einfo.get('cov') is not None:
        names, cov, method = list(einfo['names']), np.asarray(einfo['cov'], dtype=float), 'errors_corr_delta'
    elif getattr(r, 'covar', None) is not None and getattr(r, 'var_names', None):
        names, cov, method = list(r.var_names), np.asarray(r.covar, dtype=float), 'lmfit_covar_delta'
    else:
        return None, 'none'
    d = np.diag(cov)
    free = np.isfinite(d) & (d > 0)
    if not np.any(free):
        return None, 'none'
    fn = [nm for nm, f in zip(names, free) if f]
    C = cov[np.ix_(free, free)]
    sd = np.sqrt(np.diag(C))
    shape = np.shape(smfg.input_data.image_data_2D)
    xy = np.meshgrid(np.arange(shape[1]), np.arange(shape[0]))
    n = int(smfg.SE.n_components)
    S_of = lambda p, i: float(np.nansum(_sersic_component_image(p, i, xy, None, 'CPU')))
    J = np.zeros((n, len(fn)))
    for k, nm in enumerate(fn):
        m = re.match(r'^f(\d+)_', nm)
        if not m:                          # s_a: the sky does not enter a component's flux
            continue
        i = int(m.group(1))
        par = r.params[nm]
        h = rel_step * sd[k]
        hi_v = min(par.value + h, par.max) if np.isfinite(par.max) else par.value + h
        lo_v = max(par.value - h, par.min) if np.isfinite(par.min) else par.value - h
        if hi_v <= lo_v:
            continue
        pp, pm = r.params.copy(), r.params.copy()
        pp[nm].value, pm[nm].value = hi_v, lo_v
        J[i - 1, k] = (S_of(pp, i) - S_of(pm, i)) / (hi_v - lo_v)
    return J @ C @ J.T, method


def component_rows_general(smfg, input_data, comp_ids=None, band=None, freq_hz=np.nan,
                           zeropoint=None):
    """One row per fitted component of a sersic_multifit_general fit, plus one `model` row.

    Columns: every name of fit2d.ROW_COLUMNS (NaN / '' when not applicable), in that order, then
    the extras S_err_method, S_err_phot, R95_d_px, R50/R95_conv_full_px, R50/R95_d_full_px (and
    mag, mag_err when `zeropoint` is given; S_err_cov on the model row).

      S          sum of the DECONVOLVED, sky-free component image over the whole (cutout) frame,
                 in the image's units (flux_units = BUNIT, else 'image units').
      S_err      1-sigma error of that sum, propagated LINEARLY from the fit covariance
                 (`_flux_cov_general`: cov(S) = J C J^T, J = dS/dparams numerically) with
                 result_mini.errors_corr['cov'] if present, else LMFIT's result_mini.covar
                 (S_err_method says which; 'none' -> NaN). The general driver runs do_fit2D with
                 fit_errors='white', so there it is the LMFIT (independent-pixel, scale_covar)
                 covariance. The LS coadd noise is correlated on PIXEL scales (resampling; not over
                 the PSF): sum(ACF) ~ 1.6-2 on the optical mocks, so S_err (and the parameter
                 stderr) are ~1.3-1.6x too small (measured 2026-12-16; H6).
      S_err_phot compute_image_properties' total_flux_error of the convolved component in its
                 aperture: 5% systematic + noise term (+ the residual flux in the aperture).
      peak       max of the convolved sky-free component; rms the driver's scalar noise
                 (input_data.rms_res, else rms_img), also the floor of the size measurement.
      R50_conv_px, R95_conv_px / R50_d_px, R95_d_px  growth-curve radii (C50radii, C95radii;
                 equivalent circular radii sqrt(A/pi)) of the convolved / deconvolved sky-free
                 component, measured like the radio components_conv/deconv_props (see
                 `_component_sizes`): aperture inside smfg.mask, floor 1.5*rms, dilation
                 round(psf_fwhm/2) px (conv) or 2 px (deconv). Because the curve stops at the
                 floor (CLAUDE.md, "Flux/size measurement contract"), these are NOT the half-light
                 radii of the whole model: for a high-n Sersic most of the wing is below 1.5 rms.
      R50/R95_conv_full_px, R50/R95_d_full_px  the same isophotal definition (sqrt(N_f/pi),
                 `_fast_fraction_radii`) over the whole frame with no floor: fractions of the
                 full model flux S (the deconvolved R50_d_full_px is the model's half-light radius
                 within the frame, directly comparable to a truth catalogue).
      fitted params from smfg.result_mini.params; *_err = stderr (None -> NaN; NOT the
                 0.1*value fallback of smfg.results_fit). q = 1 - ell.
      at_bound / held / near  from bound_report(...) grouped by `bound_flags_by_component`.
      mag, mag_err  zeropoint - 2.5 log10(S), 1.0857 S_err/S.

    The `model` row (comp='model', comp_ID=0): S = sum of the component S, S_err = their
    quadrature sum (ignores the covariance between components; the extra S_err_cov is the error
    of the summed flux with it, sqrt(sum cov(S))), peak and sizes of the summed sky-free model images;
    fit-only columns NaN.

    is_compact: str(i) in comp_ids; comp_ids None -> i <= SE.n_IDs (the detected components)."""
    P = smfg.result_mini.params
    SE = smfg.SE
    sp = SE.sources_photometries
    n = int(SE.n_components)
    img_file = input_data.filename
    try:
        hdr = pf.getheader(img_file)
    except Exception:
        hdr = {}
    flux_units = str(hdr.get('BUNIT', '')).strip()
    if not flux_units:
        # read_data recognises Legacy Survey images (no BUNIT) as nanomaggies; any other inferred
        # unit ('mJy/px', 'mJy') names a conversion, not the units of the raw sum
        flux_units = ('nanomaggies' if getattr(input_data, 'flux_units', None) == 'nanomaggies'
                      else 'image units')
    try:
        _w = WCS(hdr).celestial
        to_world = lambda x, y: tuple(float(v) for v in _w.all_pix2world(x, y, 0))
    except Exception:
        to_world = lambda x, y: (np.nan, np.nan)
    rms = _general_noise(input_data)
    mask = None if smfg.mask is None else np.asarray(smfg.mask, dtype=bool)
    psf_fwhm = getattr(input_data, 'psf_fwhm', None)
    dil_conv = max(1, int(round(psf_fwhm / 2.0))) if psf_fwhm else 2
    dil_dec = 2

    deconv, conv, sky_conv, _ = _general_component_images(smfg)
    data = np.asarray(input_data.image_data_2D, dtype=float)
    res = data - np.asarray(smfg.model_dict['model_total_conv'], dtype=float)
    covS, s_method = _flux_cov_general(smfg)
    s_errs = (np.sqrt(np.clip(np.diag(covS), 0, None)) if covS is not None
              else np.full(n, np.nan))

    bt = bound_report(P, getattr(smfg.result_mini, 'errors_corr', None))
    flags = bound_flags_by_component(bt)
    if comp_ids is None:
        is_cmp = lambda i: i <= int(SE.n_IDs)
    else:
        _c = {str(c) for c in comp_ids}
        is_cmp = lambda i: str(i) in _c

    def stderr(k):
        return float(P[k].stderr) if (k in P and P[k].stderr is not None) else np.nan

    def sizes(cimg, dimg, residual=None):
        pc = _component_sizes(img_file, cimg, mask, rms, dil_conv)
        pd_ = _component_sizes(img_file, dimg, mask, rms, dil_dec)
        S_phot = np.nan
        if pc and residual is not None and mask is not None:
            # total_flux_error of compute_image_properties with the residual in the aperture
            S_phot = float(np.sqrt((0.05 * np.nansum(cimg[mask])) ** 2
                                   + (rms * np.sqrt(np.nansum(mask))) ** 2
                                   + np.nansum(residual[mask]) ** 2))
        g = lambda dct, k: float(dct.get(k, np.nan)) if dct else np.nan
        everywhere = np.ones(np.shape(cimg), dtype=bool)
        fc = _fast_fraction_radii(cimg, everywhere, -np.inf, [0.5, 0.95])
        fd = _fast_fraction_radii(dimg, everywhere, -np.inf, [0.5, 0.95])
        return dict(R50_conv_px=g(pc, 'C50radii'), R95_conv_px=g(pc, 'C95radii'),
                    R50_d_px=g(pd_, 'C50radii'), R95_d_px=g(pd_, 'C95radii'),
                    R50_conv_full_px=float(fc[0]), R95_conv_full_px=float(fc[1]),
                    R50_d_full_px=float(fd[0]), R95_d_full_px=float(fd[1])), S_phot

    def mags(S, S_err):
        if zeropoint is None:
            return {}
        ok = np.isfinite(S) and S > 0
        return dict(mag=float(zeropoint - 2.5 * np.log10(S)) if ok else np.nan,
                    mag_err=float(2.5 / np.log(10) * S_err / S) if ok else np.nan)

    base = dict(image=os.path.basename(img_file), obs_type='optical', band=band, freq=freq_hz)
    rows = []
    for i in range(1, n + 1):
        S = float(np.nansum(deconv[i]))
        S_err = float(s_errs[i - 1])
        x0, y0 = P[f'f{i}_x0'].value, P[f'f{i}_y0'].value
        ra, dec = to_world(x0, y0)
        Rn, nn = P[f'f{i}_Rn'], P[f'f{i}_n']
        ell = P[f'f{i}_ell'].value
        parent = sp.get(f'c{i}_parent', i)
        parent = int(parent) if parent is not None else i
        sz, S_phot = sizes(conv[i], deconv[i], residual=res)
        fl = flags.get(i, {})
        rows.append(dict(
            base, comp=f'c{i}', comp_ID=i, kind='component', type=sp.get(f'c{i}_type'),
            parent=parent, region=parent, is_compact=bool(is_cmp(i)),
            S=S, S_err=S_err, flux_units=flux_units, peak=float(np.nanmax(conv[i])), rms=rms,
            x0=x0, x0_err=stderr(f'f{i}_x0'), y0=y0, y0_err=stderr(f'f{i}_y0'), ra=ra, dec=dec,
            In=P[f'f{i}_In'].value, In_err=stderr(f'f{i}_In'),
            Rn_px=Rn.value, Rn_px_err=stderr(f'f{i}_Rn'), Rn_min=Rn.min, Rn_max=Rn.max,
            n=nn.value, n_err=stderr(f'f{i}_n'), n_min=nn.min, n_max=nn.max,
            ell=ell, ell_err=stderr(f'f{i}_ell'), q=1.0 - ell,
            PA=P[f'f{i}_PA'].value, PA_err=stderr(f'f{i}_PA'),
            R50_conv_px=sz['R50_conv_px'], R95_conv_px=sz['R95_conv_px'], R50_d_px=sz['R50_d_px'],
            at_bound=fl.get('at_bound', ''), held=fl.get('held', ''), near=fl.get('near', ''),
            S_err_method=s_method, S_err_phot=S_phot, R95_d_px=sz['R95_d_px'],
            R50_conv_full_px=sz['R50_conv_full_px'], R95_conv_full_px=sz['R95_conv_full_px'],
            R50_d_full_px=sz['R50_d_full_px'], R95_d_full_px=sz['R95_d_full_px'],
            # S here IS the full model flux: S_total carries the same value so the column means the
            # same thing on the radio and optical paths (radio S is the region flux).
            S_total=S, S_total_err=with_calibration(S, S_err), S_total_err_stat=S_err,
            S_total_err_method=s_method, S_total_cal_frac=flux_calibration_fraction(),
            S_region_frac=np.nan,
            **mags(S, S_err)))

    # the model row: sum of the components
    tot_c, tot_d = sum(conv.values()), sum(deconv.values())
    S_tot = float(np.nansum([r['S'] for r in rows]))
    S_tot_err = float(np.sqrt(np.sum(s_errs ** 2)))
    S_err_cov = float(np.sqrt(max(np.sum(covS), 0.0))) if covS is not None else np.nan
    sz, S_phot = sizes(tot_c, tot_d, residual=res)
    nan = np.nan
    rows.append(dict(
        base, comp='model', comp_ID=0, kind='model', type='model', parent=0, region=0,
        is_compact=nan, S=S_tot, S_err=S_tot_err, flux_units=flux_units,
        peak=float(np.nanmax(tot_c)), rms=rms,
        x0=nan, x0_err=nan, y0=nan, y0_err=nan, ra=nan, dec=nan, In=nan, In_err=nan,
        Rn_px=nan, Rn_px_err=nan, Rn_min=nan, Rn_max=nan, n=nan, n_err=nan, n_min=nan, n_max=nan,
        ell=nan, ell_err=nan, q=nan, PA=nan, PA_err=nan,
        R50_conv_px=sz['R50_conv_px'], R95_conv_px=sz['R95_conv_px'], R50_d_px=sz['R50_d_px'],
        at_bound='', held='', near='',
        S_err_method=s_method, S_err_phot=S_phot, R95_d_px=sz['R95_d_px'],
        R50_conv_full_px=sz['R50_conv_full_px'], R95_conv_full_px=sz['R95_conv_full_px'],
        R50_d_full_px=sz['R50_d_full_px'], R95_d_full_px=sz['R95_d_full_px'],
        # model row: the calibration term is fully correlated between components -> f * sum(S)
        S_err_cov=S_err_cov, S_total=S_tot, S_total_err=with_calibration(S_tot, S_tot_err),
        S_total_err_stat=S_tot_err, S_total_err_method=s_method,
        S_total_cal_frac=flux_calibration_fraction(),
        S_region_frac=np.nan, **mags(S_tot, S_tot_err)))
    return rows


def fit_quality_general(smfg, input_data, mask, mask_fit, rms_map=None, show=False):
    """Fit diagnostics and plain-language warnings for one sersic_multifit_general result.

    Returns (q, bt, msgs) like `fit_quality` (radio).

    The residual is data - model_total_conv, i.e. data minus the FULL model the minimiser fitted,
    sky term s_a*B included (NOT model_dict['best_residual_conv'], which adds the sky back:
    data - conv(components) when is_bkg_map_conv=True). The noise is the median of `rms_map`
    (a sigma map) inside mask_fit when given, else the scalar image rms (input_data.rms_res,
    else rms_img).
      chi2nu_rms_map        (only with rms_map) sum(((data - model)/rms_map)^2) / (N - nvarys) over
                            the finite pixels of mask_fit: the reduced chi^2 against the sigma map.
                            LMFIT's redchi is NOT that: do_fit2D's weights are normalised, so its
                            chisqr is in arbitrary units (~1e-5 on a good optical fit).
      res_rms_over_noise    mad_std(residual in mask_fit) / noise. mask_fit as passed: it still
                            contains the PSF exclusion hole (Npsf) that the minimiser skipped.
      max_abs_res_sigma     max |residual| inside `mask`, per pixel / rms_map when given,
                            else / the scalar noise.
      model_over_data_mask  sum(components, convolved) / sum(data - fitted sky) inside `mask`:
                            the sky is taken off both sides, so a large flat pedestal does not
                            push the ratio towards 1.
      chisqr, redchi, bic, aic  LMFIT's, of the (weighted, if use_weights) residual vector.
      s_a                   the fitted sky amplitude (sky_mode 'flat': image units; 'map': x bkg)."""
    from astropy.stats import mad_std
    r = smfg.result_mini
    data = np.asarray(input_data.image_data_2D, dtype=float)
    mod = np.asarray(smfg.model_dict['model_total_conv'], dtype=float)
    res = data - mod
    _, conv, sky_conv, _ = _general_component_images(smfg)
    comps = sum(conv.values())
    full = np.ones(data.shape, dtype=bool)
    m = full if mask is None else np.asarray(mask, dtype=bool)
    fm = m if mask_fit is None else np.asarray(mask_fit, dtype=bool)
    if rms_map is not None:
        rmap = np.asarray(rms_map, dtype=float)
        noise = float(np.nanmedian(rmap[fm]))
        with np.errstate(divide='ignore', invalid='ignore'):
            z = np.abs(res[m]) / rmap[m]
        max_sig = float(np.nanmax(np.where(np.isfinite(z), z, np.nan)))
        noise_from = 'rms_map'
        with np.errstate(divide='ignore', invalid='ignore'):
            zz = (res[fm] / rmap[fm]) ** 2
        zz = zz[np.isfinite(zz)]
        chi2nu = float(np.sum(zz) / max(zz.size - int(r.nvarys), 1))
    else:
        noise = _general_noise(input_data)
        max_sig = float(np.nanmax(np.abs(res[m])) / noise)
        noise_from = 'image rms'
        chi2nu = np.nan
    q = dict(success=bool(r.success), nfev=int(r.nfev), nvarys=int(r.nvarys),
             chisqr=float(r.chisqr), redchi=float(r.redchi), bic=float(r.bic), aic=float(r.aic),
             chi2nu_rms_map=chi2nu, noise=noise, noise_from=noise_from,
             res_rms_over_noise=float(mad_std(res[fm], ignore_nan=True) / noise),
             max_abs_res_sigma=max_sig,
             model_over_data_mask=float(np.nansum(comps[m]) / np.nansum((data - sky_conv)[m])),
             s_a=float(r.params['s_a'].value) if 's_a' in r.params else np.nan,
             sky_mode=getattr(smfg, 'sky_mode', None),
             zeta_norm=smfg.model_dict.get('zeta_norm', np.nan))
    bt = bound_report(r.params, getattr(r, 'errors_corr', None))
    msgs = []
    if not q['success']:
        msgs.append('the minimiser did not report success -> check the parameters and the seed')
    if q['res_rms_over_noise'] > 1.2:
        msgs.append(f"residual rms = {q['res_rms_over_noise']:.2f} x noise inside the fit mask -> "
                    "structure left unmodelled (add a component, or free a parameter)")
    if q['max_abs_res_sigma'] > 5:
        msgs.append(f"largest residual = {q['max_abs_res_sigma']:.1f} sigma inside the mask -> "
                    "an unmodelled feature (a bar, a ring, a companion, a misplaced component)")
    if abs(q['model_over_data_mask'] - 1) > 0.05:
        msgs.append(f"model / (data - sky) flux inside the mask = {q['model_over_data_mask']:.3f} -> "
                    "the model does not conserve the flux")
    for _, b in bt[bt['note'].str.startswith('AT BOUND')].iterrows():
        msgs.append(f"{b['param']} = {b['value']:.4g} is at its {b['at_bound']} bound "
                    f"[{b['min']:.4g}, {b['max']:.4g}] -> it is a limit; widen the window or change the type")
    sa = bt[(bt['param'] == 's_a') & (bt['at_bound'] != '')] if len(bt) else bt
    for _, b in sa.iterrows():
        msgs.append(f"s_a = {b['value']:.4g} is at its {b['at_bound']} bound "
                    f"[{b['min']:.4g}, {b['max']:.4g}] -> the sky wanted a larger correction; "
                    "widen sky_scale_bounds or re-estimate the background")
    if show:
        display(pd.DataFrame([q]).T.rename(columns={0: 'value'}))
        display(bt)
        print('\n'.join(['WARNINGS:'] + ['  - ' + s for s in msgs]) if msgs else 'No warnings.')
    return q, bt, msgs
