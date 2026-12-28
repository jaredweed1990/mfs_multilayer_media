%Compute Wood anomaly parameter (p_inc?) while t_inc =0 in the top layer
%
%There are more frequenct wood anomalies with larger omega
omega=10;

mu1=1;
epsilon1=1;
k1=omega*sqrt(epsilon1*mu1);

mu2=1;
epsilon2=2;
k2=omega*sqrt(epsilon2*mu2);

t_inc = 0;

%Diffraction order
m=1;
n=0;
%Find p_inc between 0 and pi so that k1^2-kappa_x_m^2-kappa_y_n^2 = 0
p_inc = pi-asin((sqrt(k1^2-(2*pi*n)^2)-2*pi*m)/k1); %approximately 1.8623092348/2*pi when omega = 8
%Check if the wavevector directs the right direction
kx = k1*sin(p_inc)*cos(t_inc);
ky = k1*sin(p_inc)*sin(t_inc);
kz = k1*cos(p_inc);
kappa_x_m = kx+2*pi*m;
kappa_y_n = ky+2*pi*n;
%double check if p_inc is correct
k1^2-kappa_x_m^2-kappa_y_n^2; %must be 0 at wood anomaly

fprintf('\n\nWood anomaly for omega=%e, epsilon_1 =%e, t_inc = %e\n\n', omega, epsilon1, t_inc);

fprintf('p_inc=%e\n\n', p_inc);

fprintf('kx=%e ky=%e kz=%e\n', kx, ky, kz);
fprintf('The value of sqrt(k1^2-kappa_x^2-kappy_y^2)=%e\n', k1^2-kappa_x_m^2-kappa_y_n^2);