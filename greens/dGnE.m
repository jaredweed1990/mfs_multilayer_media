function [E, nE] = dGnE(k, w, mu, targets, sources, dirs, norms)
    % Calculate the dyadic Green's function and its normal derivative for an 
    % electric field at <targets> with surface normals <normals> under the 
    % influence of dipoles located at <sources> oriented along <dirs>
    %
    % k:       wavenumber of the incoming waveform
    % w:       angular frequency of incoming waveform
    % mu:      permeability of the magnetic field
    % targets: Mx3 matrix of 3D points for M target points in the domain
    % sources: Nx3 matrix of 3D points for N source points in the domain
    % dirs:    Nx3 matrix of 3D vectors for dipole orientations from the 
    %          same-indexed source points <sources>
    % norms:   Mx3 matrix of 3D vectors corresponding to the normals of 
    %          the target points <targets>
    %
    % Returns both the Electric field (E) and outward normal Electric field
    % (nE) solutions.

    % Precompute constants
    M=size(targets,1); N=size(sources,1);
    dirsX=dirs(:,1).'; dirsY=dirs(:,2).'; dirsZ=dirs(:,3).';
    normsX=norms(:,1); normsY=norms(:,2); normsZ=norms(:,3);
    diff   = reshape(targets,M,1,3)-reshape(sources,1,N,3);
    rho    = vecnorm(diff,2,3);
    rho2   = rho.*rho;
    rho3   = rho2.*rho;
    rho4   = rho3.*rho;
    rho5   = rho4.*rho;
    rho6   = rho5.*rho;
    rho7   = rho6.*rho;
    Eikr   = exp(1i*k*rho);
    Eikr_k = Eikr./k^2;
    Eye    = Eikr./rho;

    % Calculate difference products
    diffX=diff(:,:,1); diffY=diff(:,:,2); diffZ=diff(:,:,3);
    d = @(x,y,z) (diffX.^x).*(diffY.^y).*(diffZ.^z);
    
    % Precompute derivative component functions
    f0 = Eikr.*(-1./rho3 + 1i*k./rho2);
    f1 = Eikr_k.*(-1./rho3 + 1i*k./rho2);
    f2 = Eikr_k.*(3./rho5 - 3*1i*k./rho4 - k^2./rho3);
    f3 = Eikr_k.*(-15./rho7 + 15*1i*k./rho6 + 6*k^2./rho5 - 1i*k^3./rho4);

    % Precompute component products
    d100=f2.*d(1,0,0); d010=f2.*d(0,1,0); d001=f2.*d(0,0,1);
    d200=f2.*d(2,0,0); d020=f2.*d(0,2,0); d002=f2.*d(0,0,2);
    d110=f2.*d(1,1,0); d101=f2.*d(1,0,1); d011=f2.*d(0,1,1);
    d300=f3.*d(3,0,0); d030=f3.*d(0,3,0); d003=f3.*d(0,0,3);
    d210=f3.*d(2,1,0); d120=f3.*d(1,2,0); d102=f3.*d(1,0,2);
    d201=f3.*d(2,0,1); d021=f3.*d(0,2,1); d012=f3.*d(0,1,2);
    d111=f3.*d(1,1,1);

    % Precompute first-order Green's derivatives
    gx=f0.*d(1,0,0); gy=f0.*d(0,1,0); gz=f0.*d(0,0,1);

    % Calculate second-order Green's derivatives with dipole influence
    gxx = (Eye + f1 + d200).*dirsX;
    gxy = (           d110).*dirsY;
    gxz = (           d101).*dirsZ;
    gyx = (           d110).*dirsX;
    gyy = (Eye + f1 + d020).*dirsY;
    gyz = (           d011).*dirsZ;
    gzx = (           d101).*dirsX;
    gzy = (           d011).*dirsY;
    gzz = (Eye + f1 + d002).*dirsZ;

    % Calculate third-order normal Green's derivatives in x
    gxxx = (gx + 3*d100 + d300).*dirsX.*normsX;
    gxyx = (       d010 + d210).*dirsY.*normsX;
    gxzx = (       d001 + d201).*dirsZ.*normsX;  
    gyxx = (       d010 + d210).*dirsX.*normsX;
    gyyx = (gx +   d100 + d120).*dirsY.*normsX;
    gyzx = (              d111).*dirsZ.*normsX;    
    gzxx = (       d001 + d201).*dirsX.*normsX;
    gzyx = (              d111).*dirsY.*normsX;
    gzzx = (gx +   d100 + d102).*dirsZ.*normsX;

    % Calculate third-order normal Green's derivatives in y
    gxxy = (gy +   d010 + d210).*dirsX.*normsY;
    gxyy = (       d100 + d120).*dirsY.*normsY;
    gxzy = (              d111).*dirsZ.*normsY;
    gyxy = (       d100 + d120).*dirsX.*normsY;
    gyyy = (gy + 3*d010 + d030).*dirsY.*normsY;
    gyzy = (       d001 + d021).*dirsZ.*normsY;
    gzxy = (              d111).*dirsX.*normsY;
    gzyy = (       d001 + d021).*dirsY.*normsY;
    gzzy = (gy +   d010 + d012).*dirsZ.*normsY;

    % Calculate third-order normal Green's derivatives in z
    gxxz = (gz +   d001 + d201).*dirsX.*normsZ;
    gxyz = (              d111).*dirsY.*normsZ;
    gxzz = (       d100 + d102).*dirsZ.*normsZ;
    gyxz = (              d111).*dirsX.*normsZ;
    gyyz = (gz +   d001 + d021).*dirsY.*normsZ;
    gyzz = (       d010 + d012).*dirsZ.*normsZ;
    gzxz = (       d100 + d102).*dirsX.*normsZ;
    gzyz = (       d010 + d012).*dirsY.*normsZ;
    gzzz = (gz + 3*d001 + d003).*dirsZ.*normsZ;

    % Return the 3MxN (2D) solutions for both E and nE
    %E  = (1i*w)*[gxx+gxy+gxz;
    E  = (1i*w)/(4*pi)*[gxx+gxy+gxz;
                 gyx+gyy+gyz;
                 gzx+gzy+gzz];
    %nE = (1i*w*mu)*[gxxx+gxxy+gxxz+gxyx+gxyy+gxyz+gxzx+gxzy+gxzz;
    nE = (1i*w)/(4*pi)*[gxxx+gxxy+gxxz+gxyx+gxyy+gxyz+gxzx+gxzy+gxzz;
                    gyxx+gyxy+gyxz+gyyx+gyyy+gyyz+gyzx+gyzy+gyzz;
                    gzxx+gzxy+gzxz+gzyx+gzyy+gzyz+gzzx+gzzy+gzzz];
end