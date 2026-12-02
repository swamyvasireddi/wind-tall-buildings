import importlib.util, numpy as np, math
spec = importlib.util.spec_from_file_location('resp', '/mnt/d/wind_tall_buildings/fem/03_response.py')
R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)
for bid in ['B50', 'B100', 'BK']:
    B = R.Building(bid)
    for th in B.dirs:
        bw, dd = B.geom(th)
        aero = R.aero_profile(B, R.load_aero(bid, th), th, bw)
        V = 30.0
        tid, z0, zmin = R.TERRAIN[2]
        fgrid = np.logspace(-2.5, 0.3, 200)
        S = R.spectra_unit(B, aero, bw, dd, z0, zmin, V, list(fgrid))
        z = B.z; H = B.zocc; io = B.iocc
        qH = S['q'][io]; bref = bw[io]
        sel = B.occ
        zz = np.where(sel, z, 0.0)
        CMD = math.sqrt(zz @ S['CD'] @ zz)/(qH*bref*H**2)
        CML = math.sqrt(zz @ S['CL'] @ zz)/(qH*bref*H**2)
        CT = math.sqrt(sel.astype(float) @ S['CT'] @ sel.astype(float))/(qH*bref**2*H)
        SM = np.array([zz @ S['SL'][k] @ zz for k in range(len(fgrid))])
        nsp = fgrid*SM/(qH*bref*H**2)**2
        k = np.argmax(nsp)
        print(f"{bid} {th}: CMD'={CMD:.3f} CML'={CML:.3f} CT'(qH b^2 H)={CT:.4f}  peak fS_ML/(qbH^2)^2={nsp[k]:.4f} at fb/UH={fgrid[k]*bref/S['Vm'][io]:.3f}  Iu_H={S['Iu'][io]:.3f}")
