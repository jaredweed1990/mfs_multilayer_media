classdef Medium < handle

    properties
        eps 
        mu  
    end

    methods
        function obj = Medium(args)
            arguments; args.eps=1; args.mu=1; end
            obj.eps = args.eps;
            obj.mu  = args.mu;
        end

        function rtn = fk(obj, omega)
            rtn = omega*sqrt(obj.eps*obj.mu);
        end
    end
end
