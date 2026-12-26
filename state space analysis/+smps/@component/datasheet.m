function UIFigure = datasheet(obj, varargin)
%DATASHEET Display component nameplate, parameters, and characteristic plots.
%
%   UIFigure = datasheet(obj)
%   UIFigure = datasheet(obj, 'PdfDir', ..., 'PythonExe', ...)
%
%   Each plot tile includes a compact 'Compare / Edit' button (and right-click
%   context menu) to open the interactive datasheet overlay & curve editor.

            p = inputParser;
            p.KeepUnmatched = true;
            addParameter(p, 'Visible', 'on');
            parse(p, varargin{:});
            visOpt = p.Results.Visible;

            % Create UIFigure and hide until all components are created
            UIFigure = uifigure('Visible', 'off', 'Scrollable', 'on');
            UIFigure.Position = [100 100 660 760];
            UIFigure.Name = [char(obj.partNumber) ' Datasheet'];

            % Consistent row pitch matching plot tile + button height
            rowPitch = 275;
            ExtraHeight = rowPitch * max(0, floor((length(obj.graphs) - 1) / 2));

            % Create NameplateParams
            NameplateParams = uitable(UIFigure);
            NameplateParams.ColumnName = {'Parameter'; 'Value'; 'Unit'};
            NameplateParams.RowName = {};
            NameplateParams.Position = [40 445+ExtraHeight 567 121];

            % Create NameplateParametersLabel
            NameplateParametersLabel = uilabel(UIFigure);
            NameplateParametersLabel.Position = [78 565+ExtraHeight 160 22];
            NameplateParametersLabel.Text = 'Nameplate Parameters';

            P = properties(obj);
            P(strcmp(P, 'parameters')) = [];
            P(strcmp(P, 'partNumber')) = [];
            P(strcmp(P, 'graphs')) = [];

            for i = 1:length(P)
                NameplateParams.Data{i,1} = P{i};
                NameplateParams.Data{i,2} = obj.(P{i});
            end

            % Create Characteristics
            Characteristics = uitable(UIFigure);
            Characteristics.ColumnName = {'Parameter'; 'Test Conditions'; 'Min'; 'Typ'; 'Max'; 'Unit'};
            Characteristics.RowName = {};
            Characteristics.Position = [40 287+ExtraHeight 567 121];

            Characteristics.Data = cell(length(obj.parameters), 6);
            for i = 1:length(obj.parameters)
                Characteristics.Data{i,1} = obj.parameters(i).name;
                Characteristics.Data{i,2} = char(obj.parameters(i).conditions(:));
                Characteristics.Data{i,3} = num2str(obj.parameters(i).min);
                Characteristics.Data{i,4} = num2str(obj.parameters(i).typ);
                Characteristics.Data{i,5} = num2str(obj.parameters(i).max);
                Characteristics.Data{i,6} = [obj.parameters(i).unit{1}, obj.parameters(i).unit{2}];
            end

            % Create CharacteristicsLabel
            CharacteristicsLabel = uilabel(UIFigure);
            CharacteristicsLabel.Position = [78 407+ExtraHeight 120 22];
            CharacteristicsLabel.Text = 'Characteristics';

            % Plot tiles with compact 'Compare / Edit' button + context menu
            plotAxes = gobjects(1, length(obj.graphs));
            for i = 1:length(obj.graphs)
                tileX = 40 + 305 * mod(i - 1, 2);
                tileY = 45 + ExtraHeight - rowPitch * floor((i - 1) / 2);

                PlotAx = uiaxes(UIFigure);
                PlotAx.Box = 'on';
                PlotAx.Position = [tileX, tileY, 260, 205];
                plotAxes(i) = PlotAx;

                renderTile(PlotAx, obj, i);

                % Right-click context menu on plot
                cm = uicontextmenu(UIFigure);
                uimenu(cm, 'Text', 'Compare / Edit against Datasheet...', ...
                    'MenuSelectedFcn', @(~,~) openEditor(obj, i, PlotAx, varargin{:}));
                PlotAx.ContextMenu = cm;

                % Compact 'Compare / Edit' button above top-right of plot tile
                uibutton(UIFigure, 'push', ...
                    'Text', 'Compare / Edit', ...
                    'FontSize', 10, ...
                    'Position', [tileX + 166, tileY + 207, 94, 20], ...
                    'Tag', sprintf('CompareEditBtn_%d', i), ...
                    'Tooltip', 'Open datasheet overlay & curve/label editor for this plot', ...
                    'ButtonPushedFcn', @(~,~) openEditor(obj, i, PlotAx, varargin{:}));
            end

            % Create DatasheetLabel
            DatasheetLabel = uilabel(UIFigure);
            DatasheetLabel.Position = [40 710+ExtraHeight 567 22];
            DatasheetLabel.Text = char(obj.partNumber);
            DatasheetLabel.FontSize = 18;
            DatasheetLabel.FontWeight = 'bold';

            % Show the figure after all components are created
            scroll(UIFigure, DatasheetLabel.Position(1:2));
            UIFigure.Visible = visOpt;
end

function renderTile(ax, obj, idx)
    cla(ax);
    if idx < 1 || idx > numel(obj.graphs)
        title(ax, '(Graph deleted)');
        return;
    end
    try
        obj.graphs(idx).plot(ax);
        title(ax, char(obj.graphs(idx).title), 'Interpreter', 'none', 'FontSize', 9);
    catch e
        title(ax, sprintf('Plot error: %s', e.message), 'Interpreter', 'none', 'FontSize', 8);
    end
end

function openEditor(obj, idx, ax, varargin)
    if idx < 1 || idx > numel(obj.graphs)
        return;
    end
    % Filter out 'Visible' option meant only for datasheet()
    fwdArgs = {};
    for k = 1:2:numel(varargin)
        if k + 1 <= numel(varargin) && ~strcmpi(varargin{k}, 'Visible')
            fwdArgs = [fwdArgs, varargin(k:k+1)]; %#ok<AGROW>
        end
    end
    obj.editGraph(idx, 'OnUpdate', @(~) renderTile(ax, obj, idx), fwdArgs{:});
end
