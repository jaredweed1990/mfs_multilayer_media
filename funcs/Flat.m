function funcdef = Flat()
    % Generate a function package for the function f(x,y)===0

    % Create function handles
    f    = @(x,y) 0*x + 0*y;
    fdx  = @(x,y) 0*x + 0*y;
    fdy  = @(x,y) 0*x + 0*y;
    fdxx = @(x,y) 0*x + 0*y;
    fdxy = @(x,y) 0*x + 0*y;
    fdyy = @(x,y) 0*x + 0*y;
    
    % Assign the handles to the a struct
    funcdef      = struct;
    funcdef.f    = f;
    funcdef.fdx  = fdx;
    funcdef.fdy  = fdy;
    funcdef.fdxx = fdxx;
    funcdef.fdxy = fdxy;
    funcdef.fdyy = fdyy;
    funcdef.text = "Flat()";