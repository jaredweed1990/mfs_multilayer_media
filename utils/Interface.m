classdef Interface < handle
    % Interface is a simple class object that holds the parameterization
    % function of an interface (i.e, surface), its vertical position within 
    % the cell, and point-generation methods. By default, an Interface is 
    % positioned at z=0 with f(x,y)===0
    %
    % See MFSsolver/funcs for a set of possible input function definitions.

    properties
        f      % Parameterized function definition z=f(x,y)
        fdx    % ∂f/∂x parameterized definition
        fdy    % ∂f/∂y parameterized definition
        fdxx
        fdxy
        fdyy
        zpos   % Vertical offset of interface within the MFS cell
        text   % Text-formatted version of the function
    end

    methods
        function obj = Interface(args)
            arguments; args.func=Flat(); args.zpos=0; end
            obj.f    = args.func.f;
            obj.fdx  = args.func.fdx;
            obj.fdy  = args.func.fdy;
            obj.fdxx = args.func.fdxx;
            obj.fdxy = args.func.fdxy;
            obj.fdyy = args.func.fdyy;
            obj.zpos = args.zpos;
            obj.text = args.func.text;
        end

        function rtn = fz(obj, x, y)
            % Return the true function value of the interface at (x,y)
            rtn = obj.f(x, y) + obj.zpos;
        end

        function rtn = fpoints(obj, x, y)
            % Create a set of vectors given by (x,y) positions
            rtn = [x, y, obj.fz(x, y)];
        end
    end
end