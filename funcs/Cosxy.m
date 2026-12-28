function funcdef = Cosxy(amp, freq, shift)
    % Generate a function package for the function f(x,y)==cos(x+y)
    % 
    % amp: amplitude of the wave
    % freq: frequency of the wave (in whole units)
    % shift: diagonal shift of the wave

    % Create function handles
    w    = 2*pi*freq;
    f    = @(x,y)  amp*cos(w*(x+y-shift));
    fdx  = @(x,y) -amp*w*sin(w*(x+y-shift));
    fdy  = @(x,y) -amp*w*sin(w*(x+y-shift));

    % Assign the handles to a struct
    funcdef      = struct;
    funcdef.f    = f;
    funcdef.fdx  = fdx;
    funcdef.fdy  = fdy;
    funcdef.text= sprintf("Cosxy(amp=%s, freq=%s, shift=%s)", ...
        num2str(amp), num2str(freq), num2str(shift));
