classdef Interface < handle
    % A surface is a simple class object that holds a function definition,
    % its vertical position within the cell, and point-generation methods.
    % See /funcs/ for a set of possible input function definitions.

    properties
        f
        fdx
        fdy
        zpos   % Vertical offset of surface within the MFS cell
        text   % textform of the function
    end

    methods
        function obj = Interface(args)
            arguments; args.func=Flat(); args.zpos=0; end
            obj.f    = args.func.f;
            obj.fdx  = args.func.fdx;
            obj.fdy  = args.func.fdy;
            obj.zpos = args.zpos;
            obj.text = args.func.text;
        end

        function rtn = fz(obj, x, y)
            % Return the true function value of the interface at (x,y)
            rtn = obj.f(x, y) + obj.zpos;
        end

        function rtn = fpoints(obj, x, y)
            % Construct a point-matrix of the interface at all (x,y)-pairs
            rtn = [x, y, obj.fz(x, y)];
        end
    end
end