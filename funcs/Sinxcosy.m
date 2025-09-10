function funcdef = Sinxcosy(amp, xfreq, yfreq, xshift, yshift)
    % Generate a function package for the function sin(x)*cos(y)
    % 
    % amp: amplitude of the wave
    % xfreq: x-frequency of the wave (in whole units)
    % yfreq: y-frequency of the wave (in whole units)
    % xshift: x-horizontal shift of the wave
    % yshift: y-horizontal shift of the wave

    % Create function handles
    f   = @(x,y)  amp*sin((2*pi*xfreq)*(x-xshift)).*cos((2*pi*yfreq)*(y-yshift));
    fdx = @(x,y)  amp*(2*pi*xfreq)*cos((2*pi*xfreq)*(x-xshift)).*cos((2*pi*yfreq)*(y-yshift));
    fdy = @(x,y) -amp*(2*pi*yfreq)*sin((2*pi*xfreq)*(x-xshift)).*sin((2*pi*yfreq)*(y-yshift));

    % Assign the handles to a struct
    funcdef     = struct;
    funcdef.f   = f;
    funcdef.fdx = fdx;
    funcdef.fdy = fdy;
    funcdef.text= sprintf("Sinxcosy(amp=%s, xfreq=%s, yfreq=%s, xshift=%s, yshift=%s)", ...
        num2str(amp), num2str(xfreq), num2str(yfreq), num2str(xshift), num2str(yshift));