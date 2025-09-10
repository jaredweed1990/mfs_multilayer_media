function funcdef = Cosxy(amp, freq, shift)
    % Generate a function package for the function cos(x+y)
    % 
    % amp: amplitude of the wave
    % freq: frequency of the wave (in whole units)
    % shift: diagnonal shift of the wave

    % Create function handles
    f   = @(x,y)  amp*cos((2*pi*freq)*(x+y-shift));
    fdx = @(x,y) -amp*(2*pi*freq)*sin((2*pi*freq)*(x+y-shift));
    fdy = @(x,y) -amp*(2*pi*freq)*sin((2*pi*freq)*(x+y-shift));

    % Assign the handles to a struct
    funcdef     = struct;
    funcdef.f   = f;
    funcdef.fdx = fdx;
    funcdef.fdy = fdy;
    funcdef.text= sprintf("Cosxy(amp=%s, freq=%s, shift=%s)", ...
        num2str(amp), num2str(freq), num2str(shift));
