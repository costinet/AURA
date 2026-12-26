classdef componentPlotData 
    %componentPlotData Summary of this class goes here
    %   Detailed explanation goes here
    
    properties
        plotData    % x-y data extracted from plot
        testConditions
        dataLabels  % labels for individual traces
        title
    end
    
    properties (Dependent)
       xLabel
       yLabel
       zLabel
    end
    
    properties (Access = protected)
        componentType
    end
    
    properties (Hidden)
        axisLabels  % string axislabel
        axisType = {'lin', 'lin'}    % two-element {x,y}, values 'log', 'norm', or 'lin'
        SIUnits
        conversionEps = 1e-8; %relative change in data acceptable from sync
        dim = 2
        axisLimits = []
        dataSource = struct('type', 'unknown', 'pdfFile', '', 'sha256', '', ...
            'page', [], 'plotBox', [], 'figureId', '', 'extractionMethod', '')
    end
    
    properties (Dependent, Hidden)
        nTraces
        type
       
        xSignal
        ySignal 
        zSignal
        
        xUnit
        yUnit
        zUnit
        
        xSI
        ySI
        zSI
        
        xMult
        yMult
        zMult
    end
        
    
    methods
        function obj = componentPlotData(type, varargin)
            %componentPlotData Construct an instance of this class
            %   Detailed explanation goes here

            if nargin == 1  && isa(type, 'componentPlotData') 
                obj = obj.loadshim(type);
                return
            end
            
            assert( isa(type, 'component') || isa(type, 'smps.component'), 'input ''type'' must be a component class or subclass of component');
            obj.componentType = type;



            
            if nargin == 2 && isa(varargin{1}, 'digitizedPlot')
%                 obj = obj.copyDigitizedPlot(varargin{1});
                dP = varargin{1};
                obj.plotData = dP.plotData;
                obj.SIUnits  = dP.SIUnits;
                
                %%Convert to base units
                for i = 1:length(obj.plotData)
                    obj.plotData{i}(:,1) = obj.plotData{i}(:,1)*obj.componentType.SIprefixes(obj.SIUnits{1});
                    obj.plotData{i}(:,2) = obj.plotData{i}(:,2)*obj.componentType.SIprefixes(obj.SIUnits{2});
                end
                obj.SIUnits = {'1', '1'};
                
                for i = 1:2
                    if dP.logAxes(i)
                        obj.axisType{i} = 'log';
                    elseif dP.normAxes(i)
                        obj.axisType{i} = 'norm';
                    else
                        obj.axisType{i} = 'lin';
                    end
                end
                obj.axisLabels  = dP.axisLabels;
                obj.dataLabels  = dP.dataLabels;
                obj.testConditions = dP.testConditions;
                obj.title = dP.getPlotTitle('short');
            elseif nargin == 2 && (isa(varargin{1}, 'componentPlotData') || isa(varargin{1}, 'smps.components.componentPlotData'))
                dP = varargin{1};
                obj.plotData = dP.plotData;
                obj.SIUnits  = dP.SIUnits;
                obj.axisType = dP.axisType;
                obj.axisLabels  = dP.axisLabels;
                obj.dataLabels  = dP.dataLabels;
                obj.testConditions = dP.testConditions;
                obj.title = dP.title;
                if isprop(dP, 'axisLimits')
                    obj.axisLimits = dP.axisLimits;
                end
                if isprop(dP, 'dataSource')
                    obj.dataSource = dP.dataSource;
                end
            end

        end
        
        function plot(obj, axes)

           if nargin < 2
               axes = gca;
           end
           hold(axes, 'off');

          
                     
           [~, xM_str, xMn] = obj.resolveSignalUnitAndMult(obj.xSignal, {});
           [~, yM_str, yMn] = obj.resolveSignalUnitAndMult(obj.ySignal, obj.dataLabels);
           for i=1:obj.nTraces

               if strcmp(obj.axisType{1}, 'log')
                   xData = abs(obj.plotData{i}(:,1)/xMn);
               else
                   xData = obj.plotData{i}(:,1)/xMn;
               end

               if strcmp(obj.axisType{2}, 'log')
                   yData = abs(obj.plotData{i}(:,2)/yMn);
               else
                   yData = obj.plotData{i}(:,2)/yMn;
               end

               if size(obj.plotData{i},2) == 2
                    plot(axes, xData, yData, '-o');
               else
                   [~, zM_str, zMn] = obj.resolveSignalUnitAndMult(obj.zSignal, obj.dataLabels);
                   if numel(obj.axisType) >= 3 && strcmp(obj.axisType{3}, 'log')
                       zData = abs(obj.plotData{i}(:,3)/zMn);
                   else
                       zData = obj.plotData{i}(:,3)/zMn;
                   end
                   xAx = unique(xData);
                   yAx = unique(yData);

                   [Xg,Yg] = meshgrid(xAx,yAx);
                   F = scatteredInterpolant(xData,yData,zData);
                   Zg = F(Xg,Yg);

                   surf(axes, Xg, Yg, Zg);
               end
               hold(axes, 'on');
           end
           legend(axes, obj.dataLabels);
           
           if ~isempty(obj.testConditions)
               h = line(axes, nan, nan, 'Color', 'none');
               entry = '';
               for i = 1:size(obj.testConditions, 1)
                    unit = obj.testConditions{i,4};
                    if strcmp(unit, 'none')
                       unit = '';
                    end
                    entry = [entry obj.testConditions{i,2}, '=', num2str(obj.testConditions{i,3}), unit, obj.testConditions{i,5} newline];
               end
               legend(axes, {obj.dataLabels{:}, entry},'location','best');
           end
           
          if strcmp(obj.axisType{1}, 'log')
               axes.XScale = 'log';
               grid(axes, 'on');
           end
           
           if strcmp(obj.axisType{2}, 'log')
               axes.YScale = 'log';
               grid(axes, 'on');
           end
           
           xU_str = obj.xUnit;
           yU_str = obj.yUnit;
           if isempty(xU_str)
               xlabel(axes, obj.xLabel);
           else
               xlabel(axes, [obj.xLabel, ' [', xM_str, xU_str, ']']);
           end
           if isempty(yU_str)
               ylabel(axes, obj.yLabel);
           else
               ylabel(axes, [obj.yLabel, ' [', yM_str, yU_str, ']']);
           end

           if size(obj.plotData{1},2) >= 3
               zU_str = obj.zUnit;
               if isempty(zU_str)
                   zlabel(axes, obj.zLabel);
               else
                   zlabel(axes, [obj.zLabel, ' [', zM_str, zU_str, ']']);
               end
           end
           
        end

        function obj = deleteTrace(obj,ind)
            assert(obj.nTraces > length(ind), 'Cannot delete all traces from plot')
            remainingCurves = setdiff(1:length(obj.plotData), ind);
            obj.plotData = {obj.plotData{remainingCurves}};
            obj.dataLabels = {obj.dataLabels{remainingCurves}};
            obj.title = obj.title(1:strfind(obj.title, "(")-2);
            if length(obj.dataLabels) > 1
                obj.title = [obj.title ' (', strjoin(obj.dataLabels, ', '), ')'];
            end

        end
        
        function cT = get.type(obj)
            cT = class(obj.componentType);
        end
        
        function xs = get.xLabel(obj)
            if isempty(obj.axisLabels)
                xs = '';
            else
                xs = obj.axisLabels{1};
            end
        end
        
        function ys = get.yLabel(obj) 
            if isempty(obj.axisLabels)
                ys = '';
            else
                ys = obj.axisLabels{2};
            end
        end

        function zs = get.zLabel(obj)
            if numel(obj.axisLabels) >= 3
                zs = obj.axisLabels{3};
            else
                zs = [];
            end
        end
        
        function xs = get.xSignal(obj)
            indX = strfind(obj.xLabel, ',');
            if ~isempty(indX)
                xs = obj.xLabel(1:indX-1);
            else
                xs = obj.xLabel;
            end
        end
        
        function ys = get.ySignal(obj)
            indY = strfind(obj.yLabel, ',');
            if ~isempty(indY)
                ys = obj.yLabel(1:indY-1);
            else
               ys = obj.yLabel;
            end
        end

         function zs = get.zSignal(obj)
            indZ = strfind(obj.zLabel, ',');
            if ~isempty(indZ)
                zs = obj.zLabel(1:indZ-1);
            else
               zs = obj.zLabel;
            end
        end
        
        function nT = get.nTraces(obj)
            nT = size(obj.plotData,2);
        end
        
        function xU = get.xUnit(obj)
            [xU, ~, ~] = obj.resolveSignalUnitAndMult(obj.xSignal, {});
        end

        function yU = get.yUnit(obj)
            [yU, ~, ~] = obj.resolveSignalUnitAndMult(obj.ySignal, obj.dataLabels);
        end    

        function zU = get.zUnit(obj)
            [zU, ~, ~] = obj.resolveSignalUnitAndMult(obj.zSignal, obj.dataLabels);
        end  
        
        function xU = get.xSI(obj)
            xU = obj.SIUnits{1}; 
        end
        
        function yU = get.ySI(obj)
            yU = obj.SIUnits{2}; 
        end

        function zU = get.zSI(obj)
            if numel(obj.SIUnits) >= 3
                zU = obj.SIUnits{3}; 
            else
                zU = '1';
            end
        end
        
        function xM = get.xMult(obj)
            if strcmp(obj.xSI, 'none') || strcmpi(obj.xSI, '1')
               xM = 1;
            else
               xM = obj.componentType.SIprefixes(obj.xSI);
            end
        end

        function yM = get.yMult(obj)
            if strcmp(obj.ySI, 'none') || strcmpi(obj.ySI, '1')
                yM = 1;
            else
                yM = obj.componentType.SIprefixes(obj.ySI);
            end
        end

        function zM = get.zMult(obj)
            if strcmp(obj.zSI, 'none') || strcmpi(obj.zSI, '1')
                zM = 1;
            else
                zM = obj.componentType.SIprefixes(obj.zSI);
            end
        end

    
        function [exact, plotTF] = eq(obj, graph)
            % [tf, plotTF] = eq(obj, graph)
            % tf is true if the two graphs are identical
            % plotTF is true if the two are the same plot, but with
            % different data
            if length(obj) > 1 && length(graph) == 1
                for i = 1:length(obj)
                    [xtf, xplotTF] = eq(obj(i), graph);
                    exact(i) = xtf;
                    plotTF(i) = xplotTF;
                end
                return
            elseif length(obj) == 1 && length(graph) > 1
                for i = 1:length(graph)
                    [xtf, xplotTF] = eq(obj, graph(i));
                    exact(i) = xtf;
                    plotTF(i) = xplotTF;
                end
                return
            elseif length(obj) > 1 && length(graph) > 1
                error('eq() is only defined when one object is singleton');
            else
                if ~isa(graph, class(obj))
                    plotTF = false; 
%                 elseif length(obj.plotData) ~= length(graph.plotData)
%                     tf = false; 
                elseif ~strcmp(obj.xSignal, graph.xSignal)
                    plotTF = false; 
                elseif ~strcmp(obj.ySignal, graph.ySignal)
                    plotTF = false; 
                elseif ~strcmp(obj.title, graph.title)
                    plotTF = false; 
                %elseif ~all(strcmp(obj.axisType, graph.axisType))
                    %tf = false; 
%                 elseif ~all(strcmp(obj.dataLabels, graph.dataLabels))
%                     tf = false; 
                else
                    plotTF = true;
                end

                % Keep physically distinct figures on the same datasheet separate
                % even when they share generic titles/labels (e.g. Isd vs Vsd at 25C vs 125C).
                if plotTF && isstruct(obj.dataSource) && isstruct(graph.dataSource) ...
                        && isfield(obj.dataSource, 'page') && isfield(graph.dataSource, 'page') ...
                        && isfield(obj.dataSource, 'plotBox') && isfield(graph.dataSource, 'plotBox') ...
                        && ~isempty(obj.dataSource.page) && ~isempty(graph.dataSource.page) ...
                        && numel(obj.dataSource.plotBox) == 4 && numel(graph.dataSource.plotBox) == 4
                    if obj.dataSource.page ~= graph.dataSource.page || ...
                            max(abs(double(obj.dataSource.plotBox(:)) - double(graph.dataSource.plotBox(:)))) > 12
                        plotTF = false;
                    end
                end

                if ~plotTF
                    exact = false; return
                else
                    if ~isequal(size(obj.plotData), size(graph.plotData))
                        exact = false; return;
                    end
                    exact = true;
                    for i = 1:length(obj.plotData)
                        if ~isequal(size(obj.plotData{i}), size(graph.plotData{i}))
                            exact = false; return;
                        end
                        % Due to storing online and returning, some
                        % resolution may be lost, so check for less then
                        % 1e-6 % difference in values
                        exact = exact && all(all(abs(obj.plotData{i} - graph.plotData{i})./max(abs(graph.plotData{i}),eps) < obj.conversionEps | ...
                                (isnan(obj.plotData{i}) & isnan(graph.plotData{i}))));
                        if ~exact
                            return;
                        end
                    end
                end
            end
        end
        
        function obj = merge(obj, newGraph, mode)
            if nargin == 2
                mode = 3; % non-interactive merge by default
            end
            
            %mode == 0 --> graphical
            %mode == 1 --> replace
            %mode == 2 --> keep old data
            %mode == 3 --> merge
            
            assert(isa(newGraph, class(obj)), ...
                ['merge can only be used on objects of the same type'] );
            [exact, plotTF] = obj.eq(newGraph);
            assert(any(plotTF) || mode == 1  , 'merge can only be used on two plots of the same type');
            if any(exact)
                warning('Merge should not be called on two identical copies');
                return
            end
            
            % so it is definitely same plot, different data
            for i = 1:length(obj.plotData)
                for j = 1:length(newGraph.plotData)
                    minL = min(length(obj.plotData{i}), length(newGraph.plotData{j}));
                    exact(i,j) =  all(abs(obj.plotData{i}(1:minL,:) - newGraph.plotData{j}(1:minL,:))./max(abs(newGraph.plotData{j}(1:minL,:)),eps) < obj.conversionEps, 1:2);
                end
            end
            newCurves = sum(exact,1) ~=1;
            
            %create a copy of the object for editing 
            %(NOT A HANDLE CLASS, so this was unecessary      
            mergedGraph = smps.components.componentPlotData(obj.componentType, obj);
            
            for i = find(newCurves)
                sameLabel = find(strcmp(obj.dataLabels, newGraph.dataLabels{i}), 1);
                if ~isempty(sameLabel)
                   %We already have the curve, but the new graph has different data
                   mergedGraph.plotData{sameLabel} = unique(sortrows([obj.plotData{sameLabel}; newGraph.plotData{i}], 1), 'rows');
                else
                    % The label is different, so it may be a new curve on
                    % the same plot
                     mergedGraph.plotData{end+1} = newGraph.plotData{i};
                     mergedGraph.dataLabels{end+1} = newGraph.dataLabels{i};
                end
                mergedTestConditions = [obj.testConditions;newGraph.testConditions];
                if ~isempty(mergedTestConditions)
                    mergedGraph.testConditions = table2cell(unique(cell2table(mergedTestConditions)));
                end
            end
            
            if mode == 1
                obj = newGraph;
            elseif mode == 2
                return
            elseif mode == 3
                obj = mergedGraph;
            elseif mode == 0
                figure;
                subplot(3,1,1)
                plot(obj, gca);
                subplot(3,1,2)
                plot(mergedGraph, gca);
                subplot(3,1,3)
                plot(newGraph, gca);
                while(1)
                    uI = input(['Conflicting data found for plot title: ' newGraph.title '\n' ...
                        'Top plot is old data, middle plot is merged data, bottom plot is new data' ... 
                        '\n Select Top [T], Middle [M], or Bottom [B] plot to save \n'], 's');
                    if strcmpi(uI,'T')
                        break
                    elseif strcmpi(uI,'B')
                        obj = mergedGraph;
                        break
                    elseif strcmpi(uI,'M')
                        obj = newGraph;
                        break
                    else
                        display('Invalid Input');
                    end     
                end
                close(gcf);
            end
        end
    end

    methods (Hidden)
        function [unitStr, multPrefix, multVal] = resolveSignalUnitAndMult(obj, signalStr, fallbackLabels)
            %RESOLVESIGNALUNITANDMULT Robust unit/multiplier lookup with zero crashes.
            %   Priority:
            %     1. signalStr via isParamOf (knownParams + paramDict aliases like 'Capacitance')
            %     2. All fallbackLabels (full label and prefix before '_'/'='/' '/digits)
            %     3. Generic component.signalTypes category ('Voltage', 'Energy', etc.)
            %     4. Safe fallback ('', '', 1)
            unitStr = '';
            multPrefix = '';
            multVal = 1;
            if isempty(obj.componentType)
                return;
            end
            ct = obj.componentType;

            % 1. Direct or aliased knownParams lookup on signalStr
            if nargin >= 2 && ~isempty(signalStr)
                sigTrim = strtrim(char(signalStr));
                if ~isempty(sigTrim)
                    try
                        [canon, valid] = isParamOf(ct, sigTrim);
                        if valid
                            idx = find(strcmpi(ct.knownParams, canon), 1);
                            if ~isempty(idx)
                                unitStr = ct.defaultUnits{idx};
                                multPrefix = ct.defaultMultipliers{idx};
                                if isKey(ct.SIprefixes, multPrefix)
                                    multVal = ct.SIprefixes(multPrefix);
                                end
                                return;
                            end
                        end
                    catch
                    end
                end
            end

            % 2. Scan all fallbackLabels (before generic signalTypes so 'Energy' + 'Eon' -> µJ!)
            if nargin >= 3 && ~isempty(fallbackLabels)
                if ~iscell(fallbackLabels)
                    fallbackLabels = cellstr(fallbackLabels);
                end
                for k = 1:numel(fallbackLabels)
                    lbl = strtrim(char(fallbackLabels{k}));
                    if isempty(lbl), continue; end
                    candidates = {lbl};
                    baseTok = regexp(lbl, '^([A-Za-z]+)', 'tokens', 'once');
                    if ~isempty(baseTok) && ~strcmp(baseTok{1}, lbl)
                        candidates{end+1} = baseTok{1}; %#ok<AGROW>
                    end
                    for ci = 1:numel(candidates)
                        try
                            [canon, valid] = isParamOf(ct, candidates{ci});
                            if valid
                                idx = find(strcmpi(ct.knownParams, canon), 1);
                                if ~isempty(idx)
                                    unitStr = ct.defaultUnits{idx};
                                    multPrefix = ct.defaultMultipliers{idx};
                                    if isKey(ct.SIprefixes, multPrefix)
                                        multVal = ct.SIprefixes(multPrefix);
                                    end
                                    return;
                                end
                            end
                        catch
                        end
                    end
                end
            end

            % 3. Generic component.signalTypes category lookup ('Voltage', 'Energy', etc.)
            if nargin >= 2 && ~isempty(signalStr)
                sigTrim = strtrim(char(signalStr));
                idxS = find(strcmpi(ct.signalTypes, sigTrim), 1);
                if ~isempty(idxS)
                    unitStr = ct.signalUnits{idxS};
                    multPrefix = '';
                    multVal = 1;
                    return;
                end
            end
        end

        function obj = loadshim(obj, orig)
            % Shim method for loading outdated versions of the class by
            % copying into all parameters.

            obj.plotData = orig.plotData;
            obj.testConditions = orig.testConditions;
            obj.dataLabels  = orig.dataLabels;
            obj.title = orig.title;
   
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
   
            obj.axisLabels = orig.axisLabels;
            obj.axisType = orig.axisType;
            obj.SIUnits = orig.SIUnits;
            if isprop(orig, 'axisLimits') && ~isempty(orig.axisLimits)
                obj.axisLimits = orig.axisLimits;
            end
            if isprop(orig, 'dataSource') && isstruct(orig.dataSource) && ~isempty(orig.dataSource)
                obj.dataSource = orig.dataSource;
            else
                obj.dataSource = struct('type', 'unknown', 'pdfFile', '', 'sha256', '', ...
                    'page', [], 'plotBox', [], 'figureId', '', 'extractionMethod', '');
            end
        end
    end
end

