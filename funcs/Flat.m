function funcdef = Flat()
    % Generate a function package for the function 1

    % Create function handles
    f   = @(x,y) 0*x + 0*y;
    fdx = @(x,y) 0*x + 0*y;
    fdy = @(x,y) 0*x + 0*y;
    
    % Assign the handles to the a struct
    funcdef     = struct;
    funcdef.f   = f;
    funcdef.fdx = fdx;
    funcdef.fdy = fdy;
    funcdef.text= "Flat()";