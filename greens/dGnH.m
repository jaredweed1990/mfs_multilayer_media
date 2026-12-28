function [H, nH] = dGnH(k, mu, targets, sources, dirs, norms)
    % Calculate the dyadic Green's function and its normal derivative for a 
    % magnetic field at <targets> with surface normals <normals> under the 
    % influence of dipoles located at <sources> oriented along <dirs>
    %
    % k: wavenumber of the incoming waveform
    % w: angular frequency of incoming waveform
    % mu: permeability of the magnetic field
    % targets: Mx3 matrix of 3D points for M target points in the domain
    % sources: Nx3 matrix of 3D points for N source points in the domain
    % dirs:    Nx3 matrix of 3D vectors for dipole orientations from the 
    %          same-indexed source points <sources>
    % norms:   Mx3 matrix of 3D vectors corresponding to the normals of 
    %   the target points <targets>
    %
    % Returns both the Magnetic field (H) and outward normal Magnetic field
    % (nH) solutions.

    % Precompute constants
    M=size(targets,1); N=size(sources,1);
    diff3d = reshape(targets,M,1,3)-reshape(sources,1,N,3);
    dirs3d = permute(repmat(dirs,1,1,M), [3,1,2]);
    prod3d = cross(diff3d, dirs3d, 3);
    rho    = vecnorm(diff3d,2,3);
    rho2   = rho.*rho;
    rho3   = rho2.*rho;
    rho5   = rho3.*rho2;
    ikr    = 1i*k*rho;
    Eikr   = exp(ikr);

    % Cell structure for fast-access
    diff = {diff3d(:,:,1), diff3d(:,:,2), diff3d(:,:,3)};
    norm = {norms(:,1), norms(:,2), norms(:,3)};
    prod = {prod3d(:,:,1), prod3d(:,:,2), prod3d(:,:,3)};
    dirs = {dirs3d(:,:,1), dirs3d(:,:,2), dirs3d(:,:,3)};

    % Component functions of first order
    f1 = 3 - 3*ikr - k^2*rho2;
    f2 = (1-ikr).*rho2;

    % Calculate the first-order derivatives for each component function
    xgx =  (              f1.*diff{1}.*prod{1}).*norm{1};
    xgy = -(dirs{3}.*f2 - f1.*diff{2}.*prod{1}).*norm{2};
    xgz =  (dirs{2}.*f2 + f1.*diff{3}.*prod{1}).*norm{3};

    ygx =  (dirs{3}.*f2 + f1.*diff{1}.*prod{2}).*norm{1};
    ygy =  (              f1.*diff{2}.*prod{2}).*norm{2};
    ygz = -(dirs{1}.*f2 - f1.*diff{3}.*prod{2}).*norm{3};

    zgx = -(dirs{2}.*f2 - f1.*diff{1}.*prod{3}).*norm{1};
    zgy =  (dirs{1}.*f2 + f1.*diff{2}.*prod{3}).*norm{2};
    zgz =  (              f1.*diff{3}.*prod{3}).*norm{3};
 
    % Return the 3MxN (2D) solutions for both H and nH
    %H   = (1/mu)*Eikr.*(1i*k*rho-1)./rho3.*prod3d;
    H   = (1/(mu*4*pi))*Eikr.*(1i*k*rho-1)./rho3.*prod3d;
    H   = reshape(permute(H,[1,3,2]),3*M,N);
    
    mat = cat(3,xgx+xgy+xgz, ygx+ygy+ygz, zgx+zgy+zgz);
    %nH  = (1/mu)*Eikr./rho5.*mat;
    nH  = (1/(mu*4*pi))*Eikr./rho5.*mat;
    nH  = reshape(permute(nH,[1,3,2]),3*M,N);
end