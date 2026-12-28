function funcdef = Sinxcosy(amp, xfreq, yfreq, xshift, yshift)
    % Generate a function package for the function f(x,y)==sin(x)*cos(y)
    % 
    % amp: amplitude of the wave
    % xfreq: x-frequency of the wave (in whole units)
    % yfreq: y-frequency of the wave (in whole units)
    % xshift: x-horizontal shift of the wave
    % yshift: y-horizontal shift of the wave

    % Create function handles
    wx   = 2*pi*xfreq;
    wy   = 2*pi*yfreq;
    f    = @(x,y)  amp*sin((wx)*(x-xshift)).*cos((wy)*(y-yshift));
    fdx  = @(x,y)  amp*(wx)*cos((wx)*(x-xshift)).*cos((wy)*(y-yshift));
    fdy  = @(x,y) -amp*(wy)*sin((wx)*(x-xshift)).*sin((wy)*(y-yshift));
    fdxx = @(x,y) -amp*(wx)^2*sin((wx)*(x-xshift)).*cos((wy)*(y-yshift));
    fdxy = @(x,y) -amp*(wx)*(wy)*cos((wx)*(x-xshift)).*sin((wy)*(y-yshift));
    fdyy = @(x,y) -amp*(wy)^2*sin((wx)*(x-xshift)).*cos((wy)*(y-yshift));

    % Assign the handles to a struct
    funcdef      = struct;
    funcdef.f    = f;
    funcdef.fdx  = fdx;
    funcdef.fdy  = fdy;
    funcdef.fdxx = fdxx;
    funcdef.fdxy = fdxy;
    funcdef.fdyy = fdyy;
    funcdef.text= sprintf("Sinxcosy(amp=%s, xfreq=%s, yfreq=%s, xshift=%s, yshift=%s)", ...
        num2str(amp), num2str(xfreq), num2str(yfreq), num2str(xshift), num2str(yshift));