classdef componentTableData
    %UNTITLED Summary of this class goes here
    %   Detailed explanation goes here
    
    properties
        name = ''
        max = []
        typ = []
        min = []
        conditions = []
    end
    
    properties (Dependent)
        unit
        mult
    end
    
    properties (Hidden)
        baseUnit
        multiplier
    end    
    
    properties (Access = protected)
        componentType
    end
    
    properties (Dependent, Hidden)
       type 
    end
    
    methods
        function obj = componentTableData(type, paramName,typVal,maxVal,minVal,testConditions, units)
            %componentTableData Construct an instance of this class
            %   Detailed explanation goes here

            if nargin == 1 && isa(type, 'componentTableData') 
                obj = obj.loadshim(type);
                return
            end

            %Make sure the type input is a valid component class
            assert( isa(type, 'component') || isa(type, 'smps.component'), 'input ''type'' must be a component class or subclass of component');
            obj.componentType = type;


            %Check that paramName is a valid paramter of component class
            [name, valid] = isParamOf(obj.componentType, paramName);
            if valid
%                 knownParamIndex = strcmp(type.paramNames, fullName);
%                 obj.name = type.knownParams{knownParamIndex};
            	obj.name = name;
            else
                warning(['Unknown parameter ' paramName ' for components of type ' class(obj.componentType) '.' newline...
                    'Known parameters are ' strjoin(obj.componentType.knownParams, ', ')]);
            end
            
            if nargin < 7
                units = '';
            end
            
            obj.typ = convertUnitsToDefault(type, obj.name, typVal, units);
            obj.max = convertUnitsToDefault(type, obj.name, maxVal, units);
            obj.min = convertUnitsToDefault(type, obj.name, minVal, units);
            obj.conditions = testConditions;
            
            obj.baseUnit = type.defaultUnits(strcmp(type.knownParams, obj.name));
            obj.multiplier = type.defaultMultipliers(strcmp(type.knownParams, obj.name));
        end
        
        function out = approx(obj)
            %approx approximate nominal value using best-available data
            if ~isempty(obj.componentType)
                unitScale = obj.componentType.SIprefixes(obj.unit{1});
            else
                unitScale = smps.components.transistor().SIprefixes(obj.unit{1});
            end
            if ~isempty(obj.typ)
                out = obj.typ*unitScale;
            elseif ~isempty(obj.max)
                out = obj.max*unitScale;
            elseif ~isempty(obj.min)
                out = obj.min*unitScale;
            else
                out = [];
            end 
        end
        
        function unit = get.unit(obj)
           unit = [obj.multiplier, obj.baseUnit];
        end
        
        function cT = get.type(obj)
            cT = class(obj.componentType);
        end

        function m = get.mult(obj)
            m = obj.componentType.SIprefixes(obj.unit{1});
        end
        
        function [tf, paramTF] = eq(obj, param)
            % [tf, paramTF] = eq(obj, param)
            % tf is true if the two table entries are identical
            % paramTF is true if the two are the same plot, but with
            % different data
            if length(obj) > 1 && length(param) == 1
                for i = 1:length(obj)
                    [xtf, xparamTF] = eq(obj(i), param);
                    tf(i) = xtf;
                    paramTF(i) = xparamTF;
                end
                return
            elseif length(obj) == 1 && length(param) > 1
                for i = 1:length(param)
                    [xtf, xparamTF] = eq(obj, param(i));
                    tf(i) = xtf;
                    paramTF(i) = xparamTF;
                end
                return
            elseif length(obj) > 1 && length(param) > 1
                error('eq() is only defined when one object is singleton');
            else
                if ~isa(param, class(obj))
                    tf = false; 
                elseif ~strcmp(obj.name, param.name)
                    tf = false; 
                elseif (~isempty(param.conditions) && isempty(obj.conditions)) ...
                        || numel(obj.conditions) ~= numel(param.conditions) ...
                        || ~all(strcmp(obj.conditions, param.conditions))
                    tf = false; 
                else
                    tf = true;
                end

                if ~tf
                    paramTF = false; return
                else
                    paramTF = true;
                    if ~isempty(obj.componentType)
                        curPrefixes = obj.componentType.SIprefixes;
                    elseif ~isempty(param.componentType)
                        curPrefixes = param.componentType.SIprefixes;
                    else
                        curPrefixes = smps.components.transistor().SIprefixes;
                    end
                    if ~isempty(param.componentType)
                        newPrefixes = param.componentType.SIprefixes;
                    else
                        newPrefixes = curPrefixes;
                    end

                    if isempty(obj.multiplier)
                        curData = [obj.max, obj.typ, obj.min];
                    else
                        if strcmp(class(obj.multiplier), 'cell')
                            curData = [obj.max, obj.typ, obj.min]*curPrefixes(obj.multiplier{:});
                        else
                            curData = [obj.max, obj.typ, obj.min]*curPrefixes(obj.multiplier);
                        end
                    end
                    if isempty(param.multiplier)
                        newData = [param.max, param.typ, param.min];
                    else
                        if strcmp(class(param.multiplier), 'cell')
                            newData = [param.max, param.typ, param.min]*newPrefixes(param.multiplier{:});
                        else
                            newData = [param.max, param.typ, param.min]*newPrefixes(param.multiplier);
                        end
                    end

                    
                    if numel(newData) == numel(curData) && all(newData == curData | (isnan(newData) & isnan(curData)) )
                        paramTF = true;
                    else
                        paramTF = false;
                    end
                                                
                end
            end
        end
    end

    methods (Hidden)
        function obj = loadshim(obj, orig)
            % Shim method for loading outdated versions of the class by
            % copying into all parameters.
            obj.name = orig.name;
            obj.max = orig.max;
            obj.typ = orig.typ;
            obj.min = orig.min;
            obj.conditions = orig.conditions;

            obj.baseUnit = orig.baseUnit;
            obj.multiplier = orig.multiplier;

            if startsWith(class(orig.componentType), 'smps.')
                obj.componentType = orig.componentType;
            elseif strcmp(class(orig.componentType), 'capacitor')
                obj.componentType = smps.components.capacitor();
            elseif strcmp(class(orig.componentType), 'transistor')
                obj.componentType = smps.components.transistor();
            elseif strcmp(class(orig.componentType), 'storedTopology')
                obj.componentType = smps.components.storedTopology();
            else
                obj.componentType = orig.componentType;
            end
        end
    end

end

