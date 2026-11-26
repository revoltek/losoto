#!/usr/bin/env python
# -*- coding: utf-8 -*-

from losoto.lib_operations import *
from losoto._logging import logger as logging

logging.debug('Loading RESONANCE module.')


def _run_parser(soltab, parser, step):
    soltabsOut = parser.getarraystr( step, 'soltabsOut', ['amplitudeResonance', 'phaseResonance'] )
    soltabPhase = parser.getstr( step, 'soltabPhase', '' )
    outFile = parser.getstr( step, 'outFile', 'resonance_fit.txt' )
    freqRange = parser.getarrayfloat( step, 'freqRange', [45e6, 0.] )
    nRes = parser.getint( step, 'nRes', 1 )
    nu0Guess = parser.getarrayfloat( step, 'nu0Guess', [62.3e6] )
    gammaGuess = parser.getarrayfloat( step, 'gammaGuess', [2.6e6] )
    nu0Range = parser.getarrayfloat( step, 'nu0Range', [0., 0.] )
    gammaRange = parser.getarrayfloat( step, 'gammaRange', [0.3e6, 10e6] )
    bgOrder = parser.getint( step, 'bgOrder', 1 )
    includeBackground = parser.getbool( step, 'includeBackground', True )
    minPoints = parser.getint( step, 'minPoints', 20 )
    robust = parser.getbool( step, 'robust', True )
    maxRms = parser.getfloat( step, 'maxRms', 0. )
    ncpu = parser.getint( step, 'ncpu', 0 )

    parser.checkSpelling( step, soltab, ['soltabsOut', 'soltabPhase', 'outFile', 'freqRange', 'nRes', 'nu0Guess',
                                         'gammaGuess', 'nu0Range', 'gammaRange', 'bgOrder', 'includeBackground',
                                         'minPoints', 'maxRms', 'ncpu', 'robust'] )
    return run( soltab, soltabsOut, soltabPhase, outFile, freqRange, nRes, nu0Guess, gammaGuess, nu0Range,
                gammaRange, bgOrder, includeBackground, minPoints, maxRms, ncpu, robust )


# --------------------------------------------------------------------------------------------------
# model helpers (frequencies in MHz inside the fit)

_NPAR_RES = 5  # nu0, Gamma, phi, A, psi


def _fano(nu, nu0, gam, phi):
    """Real generalised (Fano-like) Lorentzian: (sin phi - x cos phi) / (1 + x^2), x = (nu-nu0)/(Gamma/2)."""
    import numpy as np
    x = (nu - nu0) / (gam / 2.)
    return (np.sin(phi) - x * np.cos(phi)) / (1. + x * x)


def _model_res(p, nu, nRes):
    """Sum of the resonant terms only."""
    import numpy as np
    out = np.zeros(len(nu), dtype=complex)
    for k in range(nRes):
        nu0, gam, phi, A, psi = p[k * _NPAR_RES:(k + 1) * _NPAR_RES]
        out += A * np.exp(1j * psi) * _fano(nu, nu0, gam, phi)
    return out


def _model_bg(p, nu, nRes, bgOrder, nuRef):
    """Complex polynomial background sum_j b_j (nu - nuRef)^j."""
    import numpy as np
    out = np.zeros(len(nu), dtype=complex)
    b = p[nRes * _NPAR_RES:]
    for j in range(bgOrder + 1):
        out += (b[2 * j] + 1j * b[2 * j + 1]) * (nu - nuRef) ** j
    return out


def _fit_one(args):
    """
    Fit one (time, dir, ant) spectrum of kappa. Returns (params, errors, rms, npts, status).
    Top-level function so that it can be pickled by multiprocessing.
    """
    import numpy as np
    from scipy.optimize import least_squares

    kappa, nu, nRes, bgOrder, nuRef, starts, lo, hi, minPoints, robust = args
    npar = nRes * _NPAR_RES + 2 * (bgOrder + 1)
    nanres = (np.full(npar, np.nan), np.full(npar, np.nan), np.nan)

    m = np.isfinite(kappa)
    if m.sum() == 0: return nanres + (0, 'flagged', 0)
    if m.sum() < max(minPoints, npar): return nanres + (int(m.sum()), 'fewpoints', 0)
    y = kappa[m]; x = nu[m]

    def resid(p):
        r = _model_res(p, x, nRes) + _model_bg(p, x, nRes, bgOrder, nuRef) - y
        return np.concatenate([r.real, r.imag])

    # robust fit: soft-L1 loss, quadratic within ~3x the channel-to-channel noise, so that single bad
    # channels or snapshots (RFI, failed solutions) do not pull the fit
    if robust:
        d = np.diff(y)
        noise = 1.4826 * np.median(np.abs(np.concatenate([d.real, d.imag]))) / np.sqrt(2.)
        lsq_opts = dict(loss='soft_l1', f_scale=max(3. * noise, 1e-4))
    else:
        lsq_opts = {}

    best = None
    for p0 in starts:
        p0 = np.array(p0, dtype=float)
        # psi start: phase of the data around the expected resonance peak, background removed
        w = (x > p0[0] + 0.3) & (x < p0[0] + 2.7)
        if w.sum() > 0:
            p0[4] = np.angle(np.mean(y[w]) - (np.median(y.real) + 1j * np.median(y.imag)))
        p0 = np.clip(p0, lo + 1e-9, hi - 1e-9)
        try:
            r = least_squares(resid, p0, bounds=(lo, hi), **lsq_opts)
        except Exception:
            continue
        if best is None or r.cost < best.cost: best = r
    if best is None: return nanres + (int(m.sum()), 'fitfailed', 0)

    p = best.x.copy()
    # rms of the residual without outlier channels (> 5x the robust residual scale), number of outliers
    r = np.abs(_model_res(p, x, nRes) + _model_bg(p, x, nRes, bgOrder, nuRef) - y)
    sigma = np.median(r) / np.sqrt(np.log(4.))          # |r| is Rayleigh-distributed for complex Gaussian noise
    keep = r <= 5. * sigma
    rms = np.sqrt(np.mean(r[keep] ** 2))
    nout = int((~keep).sum())

    # 1-sigma errors from the Jacobian, scaled by the residual variance
    J = best.jac
    dof = max(2 * m.sum() - npar, 1)
    try:
        cov = np.linalg.pinv(J.T @ J) * (2. * best.cost / dof)
        err = np.sqrt(np.abs(np.diag(cov)))
    except Exception:
        err = np.full(npar, np.nan)

    status = 'ok'
    for k in range(nRes):
        i = k * _NPAR_RES
        # canonical form: (A, psi, phi) and (A, psi+pi, phi+pi) are identical -> keep psi in (-pi/2, pi/2]
        if np.cos(p[i + 4]) < 0:
            p[i + 4] += np.pi; p[i + 2] += np.pi
        p[i + 2] = np.angle(np.exp(1j * p[i + 2]))
        p[i + 4] = np.angle(np.exp(1j * p[i + 4]))
        # parameters stuck at a bound
        tol = 1e-3
        if p[i] - lo[i] < tol or hi[i] - p[i] < tol: status = 'nu0atbound'
        elif p[i + 1] - lo[i + 1] < tol or hi[i + 1] - p[i + 1] < tol: status = 'gammaatbound'

    return p, err, rms, int(m.sum()), status, nout


def _hermitian_part(J):
    """
    Polar decomposition J = H U: return H = (J J^H)^(1/2) for a stack of 2x2 matrices (...,2,2).
    For an unpolarised sky only H is constrained by the data (U is a free gauge per channel).
    """
    import numpy as np
    M = J @ np.conj(np.swapaxes(J, -1, -2))
    bad = ~np.isfinite(M).all(axis=(-1, -2))
    M[bad] = np.eye(2)
    w, V = np.linalg.eigh(M)
    w = np.sqrt(np.clip(w, 0, None))
    H = (V * w[..., None, :]) @ np.conj(np.swapaxes(V, -1, -2))
    H[bad] = np.nan
    return H


# --------------------------------------------------------------------------------------------------

def run( soltab, soltabsOut=['amplitudeResonance', 'phaseResonance'], soltabPhase='', outFile='resonance_fit.txt',
         freqRange=[45e6, 0.], nRes=1, nu0Guess=[62.3e6], gammaGuess=[2.6e6], nu0Range=[0., 0.],
         gammaRange=[0.3e6, 10e6], bgOrder=1, includeBackground=True, minPoints=20, maxRms=0., ncpu=0,
         robust=True ):
    """
    Fit a resonance model to full-Jones solutions (e.g. the ~62 MHz X-Y dipole coupling of the LBA).

    For every time, direction and antenna the full-Jones matrix J(nu) is built from the amplitude and phase
    soltabs (pols XX, XY, YX, YY) and decomposed as J = H U (polar decomposition). Only the Hermitian part
    H = (J J^H)^(1/2) is constrained by an unpolarised sky model. The normalised off-diagonal

        kappa(nu) = H_XY / ((H_XX + H_YY)/2)

    is fitted with nRes generalised (Fano-like) Lorentzians plus a complex polynomial background:

        kappa(nu) = sum_k A_k exp(i psi_k) (sin phi_k - x_k cos phi_k) / (1 + x_k^2) + sum_j b_j (nu - nu_ref)^j

    with x_k = (nu - nu0_k) / (Gamma_k / 2). phi_k sets the line shape (phi = +-90 deg: absorptive Lorentzian,
    phi = 0 / 180 deg: dispersive) and psi_k the complex phase of the coupling. (A, psi, phi) and
    (A, psi+180, phi+180) describe the same curve; the output uses psi in (-90, 90] deg.

    The model Jones matrix written to soltabsOut is the Hermitian leakage matrix

        J_res(nu) = [[1, kappa(nu)], [conj(kappa(nu)), 1]]

    evaluated on all frequencies of the input soltab (the background is held constant outside freqRange to
    avoid extrapolating the polynomial). Antennas whose fit fails (status other than "ok" in outFile) get the
    identity matrix with weight 1, i.e. no correction; antennas without any unflagged solution get weight 0.
    The fit parameters (with 1-sigma errors from the Jacobian, scaled by the residual rms) are written to outFile.

    Run it on the amplitude soltab (e.g. soltab = sol000/amplitude000); the matching phase soltab is found
    automatically (amplitudeNNN -> phaseNNN) unless soltabPhase is given. Axis selections of the step are
    applied to both soltabs and restrict which antennas/times/directions are fitted and which channels enter
    the fit (together with freqRange); the output soltabs always cover the full axes of the input, with the
    identity matrix where nothing was fitted (weight 0 only outside the selection or without data), so they
    can be applied directly (e.g. DP3 applycal
    with correction=fulljones on soltab=[amplitudeResonance,phaseResonance]).

    Parameters
    ----------
    soltabsOut : list of str, optional
        Names of the output amplitude and phase soltabs (same solset), by default
        [amplitudeResonance, phaseResonance]. Existing soltabs with these names are overwritten.

    soltabPhase : str, optional
        Name of the phase soltab in the same solset. By default derived from the input soltab name.

    outFile : str, optional
        Text file with the fit results, by default "resonance_fit.txt".

    freqRange : list of float, optional
        [min, max] frequency (Hz) used in the fit, 0 = no limit. By default [45e6, 0].

    nRes : int, optional
        Number of resonances, by default 1.

    nu0Guess : list of float, optional
        Starting resonance frequencies (Hz), one per resonance. Missing ones are placed 1.5 MHz below the
        previous one. By default [62.3e6].

    gammaGuess : list of float, optional
        Starting FWHM (Hz) per resonance. Missing ones are 1.3x the previous one. By default [2.6e6].

    nu0Range : list of float, optional
        [min, max] allowed resonance frequency (Hz). By default [0, 0] = freqRange (data range).

    gammaRange : list of float, optional
        [min, max] allowed FWHM (Hz), by default [0.3e6, 10e6].

    bgOrder : int, optional
        Order of the complex polynomial background (-1 = no background, 0 = constant leakage,
        1 = constant + slope, ...), by default 1.

    includeBackground : bool, optional
        Include the fitted background in the output Jones matrices, by default True. If False only the
        resonant term(s) are written.

    minPoints : int, optional
        Minimum number of unflagged channels for a fit, by default 20.

    robust : bool, optional
        Robust fit (soft-L1 loss with a scale of 3x the channel-to-channel noise of each spectrum), so that
        outlier channels (RFI, a bad snapshot) do not pull the fit, by default True. The reported rms is the
        plain rms of all channels.

    maxRms : float, optional
        Fits with a residual rms (in units of kappa) above this get weight 0, by default 0 = no check.

    ncpu : int, optional
        Number of processes, by default 0 = all available.
    """
    import os, time
    import multiprocessing as mp
    import numpy as np

    logging.info("Fitting resonance model to full-Jones soltab: " + soltab.name)

    solset = soltab.getSolset()
    solType = soltab.getType()
    if solType == 'amplitude':
        stAmp = soltab
        namePh = soltabPhase if soltabPhase != '' else soltab.name.replace('amplitude', 'phase')
        if namePh not in solset.getSoltabNames():
            logging.error('Phase soltab ' + namePh + ' not found. Set soltabPhase.')
            return 1
        stPh = solset.getSoltab(namePh)
    elif solType == 'phase':
        stPh = soltab
        nameAmp = soltab.name.replace('phase', 'amplitude')
        if nameAmp not in solset.getSoltabNames():
            logging.error('Amplitude soltab ' + nameAmp + ' not found.')
            return 1
        stAmp = solset.getSoltab(nameAmp)
        logging.warning('RESONANCE was given the phase soltab, using ' + nameAmp + ' as amplitude. '
                        'Give only the amplitude soltab to avoid running twice.')
    else:
        logging.warning("Soltab " + soltab.name + " is of type " + solType + ", should be amplitude. Ignoring.")
        return 1

    if len(soltabsOut) != 2:
        logging.error('soltabsOut must contain two names: [amplitudeOut, phaseOut].')
        return 1

    # use the same selection on both soltabs
    axes = stAmp.getAxesNames()
    if axes != stPh.getAxesNames() or \
       any(len(stAmp.getAxisValues(a, ignoreSelection=True)) != len(stPh.getAxisValues(a, ignoreSelection=True)) for a in axes):
        logging.error('Amplitude and phase soltabs have different axes.')
        return 1
    if soltab is stAmp: stPh.selection = list(stAmp.selection)
    else: stAmp.selection = list(stPh.selection)

    for a in ['freq', 'ant', 'pol']:
        if a not in axes:
            logging.error('RESONANCE needs axis %s in %s.' % (a, stAmp.name))
            return 1
    pols = list(stAmp.getAxisValues('pol'))
    if not all(p in pols for p in ['XX', 'XY', 'YX', 'YY']):
        logging.error('RESONANCE needs full-Jones solutions with pols XX, XY, YX, YY (got %s).' % pols)
        return 1
    ipol = [pols.index(p) for p in ['XX', 'XY', 'YX', 'YY']]

    # read values; bring to (time, dir, ant, freq, pol), adding missing axes
    order = ['time', 'dir', 'ant', 'freq', 'pol']
    def _to_std(v):
        present = [a for a in order if a in axes]
        v = np.transpose(v, [axes.index(a) for a in present])
        for k, a in enumerate(order):
            if a not in axes: v = np.expand_dims(v, k)
        return v
    def _from_std(v):
        v = np.squeeze(v, axis=tuple(k for k, a in enumerate(order) if a not in axes))
        present = [a for a in order if a in axes]
        return np.transpose(v, [present.index(a) for a in axes])

    amp = _to_std(stAmp.getValues(retAxesVals=False))
    ph = _to_std(stPh.getValues(retAxesVals=False))
    w = _to_std(stAmp.getValues(retAxesVals=False, weight=True)) * _to_std(stPh.getValues(retAxesVals=False, weight=True))
    vals = amp * np.exp(1j * ph)
    vals[w == 0] = np.nan
    vals = vals[..., ipol]                                                # XX, XY, YX, YY
    J = vals.reshape(vals.shape[:-1] + (2, 2))                           # (time, dir, ant, freq, 2, 2)
    H = _hermitian_part(J)
    norm = 0.5 * (H[..., 0, 0].real + H[..., 1, 1].real)
    with np.errstate(invalid="ignore", divide="ignore"): kappa = H[..., 0, 1] / norm                                           # (time, dir, ant, freq)

    freqs = stAmp.getAxisValues('freq')
    nu = freqs / 1e6
    fmin = freqRange[0] / 1e6 if freqRange[0] > 0 else nu.min()
    fmax = freqRange[1] / 1e6 if len(freqRange) > 1 and freqRange[1] > 0 else nu.max()
    fsel = (nu >= fmin) & (nu <= fmax)
    if fsel.sum() == 0:
        logging.error('No frequencies within freqRange.')
        return 1
    nuFit = nu[fsel]
    nuRef = round(0.5 * (nuFit.min() + nuFit.max()), 3)

    # starting points and bounds (MHz)
    nu0g = [g / 1e6 for g in nu0Guess]
    while len(nu0g) < nRes: nu0g.append(nu0g[-1] - 1.5)
    gamg = [g / 1e6 for g in gammaGuess]
    while len(gamg) < nRes: gamg.append(gamg[-1] * 1.3)
    n0lo = nu0Range[0] / 1e6 if nu0Range[0] > 0 else nuFit.min()
    n0hi = nu0Range[1] / 1e6 if len(nu0Range) > 1 and nu0Range[1] > 0 else nuFit.max()
    lo, hi = [], []
    for k in range(nRes):
        lo += [n0lo, gammaRange[0] / 1e6, -2 * np.pi, 0., -2 * np.pi]
        hi += [n0hi, gammaRange[1] / 1e6, 2 * np.pi, 5., 2 * np.pi]
    lo += [-2.] * (2 * (bgOrder + 1)); hi += [2.] * (2 * (bgOrder + 1))
    lo = np.array(lo); hi = np.array(hi)
    starts = []
    for dnu in (-0.8, 0., 0.8):
        for phi in (-0.8, 0., 0.8):
            for phi2 in ((0., 1.) if nRes > 1 else (None,)):
                p0 = [nu0g[0] + dnu, gamg[0], phi, 0.3, 0.]
                for k in range(1, nRes): p0 += [nu0g[k], gamg[k], phi2, 0.05, 0.]
                p0 += [0.] * (2 * (bgOrder + 1))
                starts.append(p0)

    nt, nd, na = kappa.shape[:3]
    times = stAmp.getAxisValues('time') if 'time' in axes else [np.nan]
    dirs = stAmp.getAxisValues('dir') if 'dir' in axes else ['-']
    ants = stAmp.getAxisValues('ant')
    jobs, keys = [], []
    for it in range(nt):
        for idd in range(nd):
            for ia in range(na):
                jobs.append((kappa[it, idd, ia, fsel], nuFit, nRes, bgOrder, nuRef, starts, lo, hi, minPoints, robust))
                keys.append((it, idd, ia))

    if ncpu == 0: ncpu = nproc()
    ncpu = max(1, min(ncpu, len(jobs)))
    logging.info('Fitting %i spectra (%i resonance(s), background order %i, %.2f-%.2f MHz) on %i cpu(s).'
                 % (len(jobs), nRes, bgOrder, nuFit.min(), nuFit.max(), ncpu))
    if ncpu > 1:
        with mp.Pool(ncpu) as pool: results = pool.map(_fit_one, jobs, chunksize=1)
    else:
        results = [_fit_one(j) for j in jobs]

    # build the model Jones matrices on the full (unselected) axes: antennas/times/directions that were not
    # selected or not fitted get the identity with weight 0; the model is evaluated on all frequencies
    fullVals = {a: stAmp.getAxisValues(a, ignoreSelection=True) for a in axes}
    fullLen = lambda a: len(fullVals[a]) if a in axes else 1
    def _idx(a, sel):
        if a not in axes: return [0]
        full = list(fullVals[a])
        return [full.index(v) for v in sel]
    tIdx = _idx('time', times); dIdx = _idx('dir', dirs); aIdx = _idx('ant', ants)
    nuAll = fullVals['freq'] / 1e6
    polsAll = list(fullVals['pol'])
    jXX, jXY, jYX, jYY = [polsAll.index(p) for p in ['XX', 'XY', 'YX', 'YY']]
    nuBg = np.clip(nuAll, nuFit.min(), nuFit.max())
    outAmp = np.zeros((fullLen('time'), fullLen('dir'), fullLen('ant'), len(nuAll), len(polsAll)))
    outPh = np.zeros_like(outAmp)
    outW = np.zeros_like(outAmp)
    outAmp[..., jXX] = 1.; outAmp[..., jYY] = 1.
    nok = 0
    for n, ((it, idd, ia), (p, err, rms, npts, status, nout)) in enumerate(zip(keys, results)):
        if status == 'ok' and maxRms > 0 and rms > maxRms:
            status = 'highrms'
            results[n] = (p, err, rms, npts, status, nout)
        o = (tIdx[it], dIdx[idd], aIdx[ia])
        if status != 'ok':
            # no usable fit: identity (no correction). Weight 0 only where there were no data at all, so
            # that applying the table (e.g. DP3 applycal) does not flag dipoles that merely failed the fit.
            if status != 'flagged': outW[o] = 1.
            continue
        k = _model_res(p, nuAll, nRes)
        if includeBackground: k = k + _model_bg(p, nuBg, nRes, bgOrder, nuRef)
        outAmp[o + (slice(None), jXY)] = np.abs(k); outPh[o + (slice(None), jXY)] = np.angle(k)
        outAmp[o + (slice(None), jYX)] = np.abs(k); outPh[o + (slice(None), jYX)] = -np.angle(k)
        outW[o] = 1.
        nok += 1
    # pols other than XX, XY, YX, YY (should not exist) keep amp 0 and weight 0

    axesVals = [fullVals[a] for a in axes]
    for name, typ, v in ((soltabsOut[0], 'amplitude', outAmp), (soltabsOut[1], 'phase', outPh)):
        if name in solset.getSoltabNames():
            logging.warning('Soltab %s exists. Overwriting...' % name)
            solset.getSoltab(name).delete()
        st = solset.makeSoltab(soltype=typ, soltabName=name, axesNames=axes, axesVals=axesVals,
                               vals=_from_std(v), weights=_from_std(outW))
        st.addHistory('Created by RESONANCE operation from %s and %s (nRes=%i, bgOrder=%i, freqRange=%.2f-%.2f MHz, '
                      'includeBackground=%s, robust=%s).' % (stAmp.name, stPh.name, nRes, bgOrder, nuFit.min(),
                                                             nuFit.max(), includeBackground, robust))

    # text output
    resCols = ['nu0_MHz', 'e_nu0', 'Gamma_MHz', 'e_Gamma', 'Q', 'phi_deg', 'e_phi', 'A', 'e_A', 'psi_deg', 'e_psi']
    cols = ['ant', 'time', 'dir', 'status', 'npts', 'rms', 'nout']
    for k in range(nRes): cols += ['%s_%i' % (c, k + 1) for c in resCols]
    for j in range(bgOrder + 1): cols += ['b%i_re' % j, 'b%i_im' % j]
    r2d = 180. / np.pi
    with open(outFile, 'w') as f:
        f.write('# RESONANCE fit, %s, h5parm %s, soltabs %s/%s + %s\n' % (time.strftime('%Y-%m-%d %H:%M:%S'),
                os.path.basename(stAmp.obj._v_file.filename), solset.name, stAmp.name, stPh.name))
        f.write('# kappa(nu) = H_XY/((H_XX+H_YY)/2), H = (J J^H)^(1/2) (polar decomposition J = H U)\n')
        f.write('# kappa(nu) = sum_k A_k exp(i psi_k) (sin phi_k - x_k cos phi_k)/(1+x_k^2) + sum_j b_j (nu-nu_ref)^j,'
                ' x_k = (nu-nu0_k)/(Gamma_k/2), Q = nu0/Gamma\n')
        f.write('# nu in MHz, nu_ref = %.3f MHz, fit range %.3f-%.3f MHz, %s fit, errors 1 sigma (rms-scaled), rms in units of kappa without outlier channels (> 5 sigma, their number: nout)\n'
                % (nuRef, nuFit.min(), nuFit.max(), 'robust (soft-L1)' if robust else 'least-squares'))
        f.write('# status: ok | flagged | fewpoints | fitfailed | nu0atbound | gammaatbound | highrms '
                '(only "ok" fits are written to %s, the others get the identity)\n' % ', '.join(soltabsOut))
        f.write('# ' + ' '.join(cols) + '\n')
        for (it, idd, ia), (p, err, rms, npts, status, nout) in zip(keys, results):
            row = ['%-10s' % ants[ia], '%.3f' % times[it], str(dirs[idd]).replace(' ', ''), '%-12s' % status, '%4i' % npts,
                   '%.5f' % rms, '%3i' % nout]
            for k in range(nRes):
                i = k * _NPAR_RES
                nu0, gam, phi, A, psi = p[i:i + 5]; e = err[i:i + 5]
                row += ['%.4f' % nu0, '%.4f' % e[0], '%.4f' % gam, '%.4f' % e[1], '%.2f' % (nu0 / gam),
                        '%.2f' % (phi * r2d), '%.2f' % (e[2] * r2d), '%.5f' % A, '%.5f' % e[3], '%.2f' % (psi * r2d), '%.2f' % (e[4] * r2d)]
            row += ['%.5f' % b for b in p[nRes * _NPAR_RES:]]
            f.write(' '.join(row) + '\n')
    logging.info('Fit results written to %s.' % outFile)

    # summary
    okp = np.array([r[0] for r in results if r[4] == 'ok'])
    okr = np.array([r[2] for r in results if r[4] == 'ok'])
    stats = {}
    for r in results: stats[r[4]] = stats.get(r[4], 0) + 1
    logging.info('Fit status: ' + ', '.join('%s: %i' % (s, n) for s, n in sorted(stats.items())))
    if nok > 0:
        mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
        for k in range(nRes):
            i = k * _NPAR_RES
            logging.info('Resonance %i: nu0 %.2f +- %.2f MHz, Gamma %.2f +- %.2f MHz, phi %.0f deg, A %.3f +- %.3f, psi %.0f deg (median +- robust std over %i fits)'
                         % (k + 1, np.median(okp[:, i]), mad(okp[:, i]), np.median(okp[:, i + 1]), mad(okp[:, i + 1]),
                            np.angle(np.mean(np.exp(1j * okp[:, i + 2]))) * r2d, np.median(okp[:, i + 3]), mad(okp[:, i + 3]),
                            np.angle(np.mean(np.exp(1j * okp[:, i + 4]))) * r2d, nok))
        logging.info('Residual rms: median %.4f, 90th percentile %.4f' % (np.median(okr), np.percentile(okr, 90)))
    else:
        logging.warning('No successful fit.')
        return 1

    return 0
