function E = GE(k, w, targets, sources, dirs)
    % Calculate the fundamental electric solution at <targets> under the 
    % influence of dipoles located at <sources> oriented along <dirs>
    %
    % k: wavenumber of the incoming waveform
    % w: angular frequency of incoming waveform
    % mu: permeability of the magnetic field
    % targets: Mx3 matrix of 3D points for M target points in the domain
    % sources: Nx3 matrix of 3D points for N source points in the domain
    % dirs:    Nx3 matrix of 3D vectors for dipole orientations from the 
    %          same-indexed source points <sources>

    % Precompute constants
    M=size(targets,1); N=size(sources,1);
    dirsX=dirs(:,1).'; dirsY=dirs(:,2).'; dirsZ=dirs(:,3).';
    diff   = reshape(targets,M,1,3)-reshape(sources,1,N,3);
    rho    = vecnorm(diff,2,3);
    rho2   = rho.*rho; 
    rho3   = rho2.*rho; 
    rho4   = rho3.*rho;
    rho5   = rho4.*rho;
    Eikr   = exp(1i*k*rho);
    Eikr_k = Eikr./k^2;
    Eye    = Eikr./rho;

    % Calculate difference products
    diffX=diff(:,:,1); diffY=diff(:,:,2); diffZ=diff(:,:,3);
    d = @(x,y,z) (diffX.^x).*(diffY.^y).*(diffZ.^z);

    % Precompute derivative component functions
    f1 = Eikr_k.*(-1./rho3 + 1i*k./rho2);
    f2 = Eikr_k.*(3./rho5 - 3*1i*k./rho4 - k^2./rho3);

    % Precompute component products
    d200=f2.*d(2,0,0); d020=f2.*d(0,2,0); d002=f2.*d(0,0,2);
    d110=f2.*d(1,1,0); d101=f2.*d(1,0,1); d011=f2.*d(0,1,1);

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
    
    % Return the MxNx3 solution matrix
    %E = (1i*w*mu/(4*pi))*cat(3,gxx+gxy+gxz,gyx+gyy+gyz,gzx+gzy+gzz);
    %E = (1i*w)*cat(3,gxx+gxy+gxz,gyx+gyy+gyz,gzx+gzy+gzz);
    E = (1i*w)/(4*pi)*cat(3,gxx+gxy+gxz,gyx+gyy+gyz,gzx+gzy+gzz);
end