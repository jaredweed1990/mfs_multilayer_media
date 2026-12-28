function H = GH(k, mu, targets, sources, dirs)
    % Calculate the fundamental magnetic solution at <targets> under the 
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
    dist   = reshape(targets,M,1,3)-reshape(sources,1,N,3);
    dirs3d = permute(repmat(dirs,1,1,M),[3,1,2]);
    prod   = cross(dist,dirs3d,3);
    rho    = vecnorm(dist,2,3);
    Eikr   = exp(1i*k*rho);

    % Return the MxNx3 solution matrix
    % Ref: Efficient numerical solution of electromagnetic scattering from 
    %      doubly-periodic arrays of axisymmetric objects, pp2 (1a)
    %H = (1/mu)*Eikr.*(1i*k*rho-1)./rho.^3.*prod;
    H = (1/(mu*4*pi))*Eikr.*(1i*k*rho-1)./rho.^3.*prod;
end