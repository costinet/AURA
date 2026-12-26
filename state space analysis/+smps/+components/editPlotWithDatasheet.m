function edFig = editPlotWithDatasheet(compObj, graphIdx, varargin)
%EDITPLOTWITHDATASHEET Interactive datasheet comparison & curve/label editor.
%
%   edFig = smps.components.editPlotWithDatasheet(compObj, graphIdx)
%   edFig = smps.components.editPlotWithDatasheet(compObj, graphIdx, ...
%               'PdfPath', ..., 'PdfDir', ..., 'OnUpdate', @fn, 'PythonExe', ...)
%
%   Opens a 2-panel uifigure overlaying compObj.graphs(graphIdx) onto the
%   source datasheet PDF (when available) so curves, labels, axis limits,
%   scale types, and calibration boxes can be inspected, edited interactively,
%   and applied in memory or saved back to AURAdb (with automatic backup and
%   '+manual' extractionMethod protection against future batch overwrites).
%
%   This function drafted by Gemini Neon (Medium), Dec 2026


    p = inputParser;
    addParameter(p, 'PdfPath', '');
    addParameter(p, 'PdfDir', '');
    addParameter(p, 'PythonExe', '');
    addParameter(p, 'Dpi', 220);
    addParameter(p, 'OnUpdate', []);
    addParameter(p, 'Visible', 'on');
    parse(p, varargin{:});
    opts = p.Results;

    assert(graphIdx >= 1 && graphIdx <= numel(compObj.graphs), ...
        'Graph index %d out of range (1..%d).', graphIdx, numel(compObj.graphs));

    origGraph = compObj.graphs(graphIdx);
    % Deep copy into editable working graph
    workGraph = smps.components.componentPlotData(compObj, origGraph);
    if isempty(workGraph.axisType) || numel(workGraph.axisType) < 2
        workGraph.axisType = {'lin', 'lin'};
    end
    if isempty(workGraph.axisLabels) || numel(workGraph.axisLabels) < 2
        workGraph.axisLabels = {'X', 'Y'};
    end

    % Default display multipliers
    [xUnitStr, xMultPref, xMultVal] = workGraph.resolveSignalUnitAndMult(workGraph.xSignal, {});
    [yUnitStr, yMultPref, yMultVal] = workGraph.resolveSignalUnitAndMult(workGraph.ySignal, workGraph.dataLabels);
    if xMultVal == 0, xMultVal = 1; end
    if yMultVal == 0, yMultVal = 1; end

    % Ensure axisLimits populated (in base SI)
    if numel(workGraph.axisLimits) ~= 4
        workGraph.axisLimits = inferAxisLimits(workGraph);
    end

    % Normalize dataSource struct
    ds = normalizeDataSource(workGraph.dataSource);
    workGraph.dataSource = ds;

    % Resolve Python executable (cross-platform, no hardcoded personal paths)
    pyExe = resolvePythonExe(opts.PythonExe);

    % Resolve PDF path & render background if available
    pdfPath = resolvePdfPath(ds.pdfFile, opts.PdfPath, opts.PdfDir);
    bgState = struct('hasBg', false, 'img', [], 'imgGray', [], 'axisBox', [], ...
                     'tempPng', '', 'pdfPath', pdfPath, 'padPt', [55, 28, 22, 42], ...
                     'dpi', opts.Dpi, 'cropX0', 0, 'cropY0', 0, 'errorMsg', '');

    if ~isempty(pdfPath) && isfile(pdfPath) && ~isempty(ds.page) && numel(ds.plotBox) == 4
        try
            bgState = renderPdfRegion(bgState, pdfPath, round(ds.page), double(ds.plotBox(:))', pyExe);
        catch e
            bgState.errorMsg = e.message;
            warning('editPlotWithDatasheet:PdfRenderFailed', ...
                '%s Opening in data-only mode.', e.message);
        end
    end

    % Shared mutable state handle (struct stored inside closure)
    S = struct();
    S.compObj = compObj;
    S.graphIdx = graphIdx;
    S.origGraph = snapshotGraph(origGraph);
    S.graph = snapshotGraph(workGraph);
    S.bg = bgState;
    S.pyExe = pyExe;
    S.onUpdate = opts.OnUpdate;
    S.xUnitStr = xUnitStr; S.xMultPref = xMultPref; S.xMultVal = xMultVal;
    S.yUnitStr = yUnitStr; S.yMultPref = yMultPref; S.yMultVal = yMultVal;
    S.activeTrace = 1;
    S.visibleMask = true(1, max(1, numel(S.graph.plotData)));
    S.selectedPt = [];
    S.draggingPt = false;
    S.editMode = 'navigate'; % 'navigate'|'drag'|'add'|'boxdel'|'trimleft'|'trimright'|'swapleft'
    S.undoStack = {};
    S.redoStack = {};
    S.calibRoi = [];
    S.boxRoi = [];
    S.colors = lines(max(12, numel(S.graph.plotData) + 4));
    S.hImg = [];
    S.hCalib = [];
    S.hLines = gobjects(0);
    S.hSel = [];
    S.updatingUi = false;

    % --- Build 2-Panel uifigure ---
    figName = sprintf('Compare / Edit: %s — %s', char(compObj.partNumber), char(S.graph.title));
    edFig = uifigure('Name', figName, 'Position', [60 40 1360 840], ...
        'Visible', opts.Visible, 'Color', [0.96 0.96 0.97], ...
        'KeyPressFcn', @onKeyPress, ...
        'CloseRequestFcn', @onClose);

    rootGrid = uigridlayout(edFig, [1, 2]);
    rootGrid.ColumnWidth = {'1x', 395};
    rootGrid.RowHeight = {'1x'};
    rootGrid.Padding = [6 6 6 6];
    rootGrid.ColumnSpacing = 8;

    % === LEFT PANEL: Toolbar + Overlay Canvas + Status ===
    leftGrid = uigridlayout(rootGrid, [4, 1]);
    leftGrid.Layout.Row = 1; leftGrid.Layout.Column = 1;
    leftGrid.RowHeight = {32, 30, '1x', 24};
    leftGrid.Padding = [0 0 0 0];
    leftGrid.RowSpacing = 4;

    % Row 1: Primary editing mode buttons
    modeBar = uigridlayout(leftGrid, [1, 8]);
    modeBar.Layout.Row = 1; modeBar.Layout.Column = 1;
    modeBar.Padding = [0 0 0 0]; modeBar.ColumnSpacing = 4;
    modeBar.ColumnWidth = {'1x','1x','1x','1x','1x','1x','1.1x','0.9x'};

    btnNav   = uibutton(modeBar, 'state', 'Text', 'Navigate',      'Value', true,  'ValueChangedFcn', @(s,~) setMode('navigate', s));
    btnDrag  = uibutton(modeBar, 'state', 'Text', 'Drag / Del Pt', 'Value', false, 'ValueChangedFcn', @(s,~) setMode('drag', s));
    btnAdd   = uibutton(modeBar, 'state', 'Text', 'Add / Trace',   'Value', false, 'ValueChangedFcn', @(s,~) setMode('add', s));
    btnBoxD  = uibutton(modeBar, 'state', 'Text', 'Box Delete',    'Value', false, 'ValueChangedFcn', @(s,~) setMode('boxdel', s));
    btnTrimL = uibutton(modeBar, 'state', 'Text', 'Trim < Click',  'Value', false, 'ValueChangedFcn', @(s,~) setMode('trimleft', s));
    btnTrimR = uibutton(modeBar, 'state', 'Text', 'Trim > Click',  'Value', false, 'ValueChangedFcn', @(s,~) setMode('trimright', s));
    btnSwapT = uibutton(modeBar, 'state', 'Text', 'Split+Swap <X', 'Value', false, 'ValueChangedFcn', @(s,~) setMode('swapleft', s), ...
        'Tooltip', 'Optional: swap left-of-click segments between active trace and another chosen trace.');
    btnReset = uibutton(modeBar, 'push',  'Text', 'Reset',         'ButtonPushedFcn', @(~,~) onReset());
    modeBtns = [btnNav, btnDrag, btnAdd, btnBoxD, btnTrimL, btnTrimR, btnSwapT];

    % Row 2: Background & Undo/Redo controls
    bgBar = uigridlayout(leftGrid, [1, 9]);
    bgBar.Layout.Row = 2; bgBar.Layout.Column = 1;
    bgBar.Padding = [0 0 0 0]; bgBar.ColumnSpacing = 5;
    bgBar.ColumnWidth = {78, 56, 100, 82, 86, 86, 80, 62, 62};

    chkShowPdf = uicheckbox(bgBar, 'Text', 'Show PDF', 'Value', S.bg.hasBg, 'ValueChangedFcn', @(~,~) redrawCanvas());
    lblOp = uilabel(bgBar, 'Text', 'Opacity:', 'HorizontalAlignment', 'right'); %#ok<NASGU>
    sldOpacity = uislider(bgBar, 'Limits', [0.1 1.0], 'Value', 0.85, 'MajorTicks', [], 'MinorTicks', [], ...
        'ValueChangedFcn', @(~,~) updateOpacity());
    chkCalib = uicheckbox(bgBar, 'Text', 'Calib Box', 'Value', true, 'ValueChangedFcn', @(~,~) redrawCanvas());
    chkSnap  = uicheckbox(bgBar, 'Text', 'Snap Ink', 'Value', true, 'Tooltip', 'Snap added/dragged points to darkest PDF ink within ±6 px');
    chkSortX = uicheckbox(bgBar, 'Text', 'Sort by X', 'Value', true, 'Tooltip', 'Uncheck for foldback curves (e.g. SOA)');
    btnCalibDrag = uibutton(bgBar, 'state', 'Text', 'Edit Box', 'Value', false, 'ValueChangedFcn', @(s,~) toggleCalibDrag(s.Value));
    btnUndo = uibutton(bgBar, 'push', 'Text', 'Undo', 'ButtonPushedFcn', @(~,~) onUndo());
    btnRedo = uibutton(bgBar, 'push', 'Text', 'Redo', 'ButtonPushedFcn', @(~,~) onRedo());

    % Row 3: Overlay Axes
    ax = uiaxes(leftGrid);
    ax.Layout.Row = 3; ax.Layout.Column = 1;
    ax.Box = 'on';
    ax.Toolbar.Visible = 'on';

    % Row 4: Cursor & status readout
    readoutGrid = uigridlayout(leftGrid, [1, 2]);
    readoutGrid.Layout.Row = 4; readoutGrid.Layout.Column = 1;
    readoutGrid.Padding = [2 0 2 0];
    readoutGrid.ColumnWidth = {'1x', 300};
    lblStatus = uilabel(readoutGrid, 'Text', 'Ready. Pick an edit mode or click a trace in the right table.');
    lblCursor = uilabel(readoutGrid, 'Text', 'X = --, Y = --', 'HorizontalAlignment', 'right', 'FontName', 'Consolas');

    % === RIGHT PANEL: Inspector, Limits, Traces, Save ===
    rightPanel = uipanel(rootGrid, 'Title', 'Inspector & Persistence', 'FontWeight', 'bold');
    rightPanel.Layout.Row = 1; rightPanel.Layout.Column = 2;

    rGrid = uigridlayout(rightPanel, [11, 2]);
    rGrid.ColumnWidth = {88, '1x'};
    rGrid.RowHeight = {28, 24, 26, 26, 26, 24, 58, 22, '1x', 58, 66};
    rGrid.Padding = [8 8 8 8];
    rGrid.RowSpacing = 5;
    rGrid.ColumnSpacing = 6;

    % Row 1: PDF provenance & Attach button
    pdfBtnGrid = uigridlayout(rGrid, [1, 2]);
    pdfBtnGrid.Layout.Row = 1; pdfBtnGrid.Layout.Column = [1 2];
    pdfBtnGrid.Padding = [0 0 0 0]; pdfBtnGrid.ColumnWidth = {'1x', 120};
    lblPdf = uilabel(pdfBtnGrid, 'Text', formatPdfBanner(S.bg, S.graph.dataSource), 'FontSize', 11, 'WordWrap', 'on');
    btnAttachPdf = uibutton(pdfBtnGrid, 'push', 'Text', 'Attach PDF...', 'ButtonPushedFcn', @(~,~) onAttachPdf());

    % Row 2: Page & extractionMethod
    uilabel(rGrid, 'Text', 'Page / Method:');
    pgGrid = uigridlayout(rGrid, [1, 3]);
    pgGrid.Padding = [0 0 0 0]; pgGrid.ColumnWidth = {65, 58, '1x'};
    spnPage = uispinner(pgGrid, 'Limits', [1 999], 'Value', max(1, getNumericDefault(ds.page, 1)), ...
        'ValueChangedFcn', @(~,~) onPageChanged());
    btnRerender = uibutton(pgGrid, 'push', 'Text', 'Reload', 'ButtonPushedFcn', @(~,~) onPageChanged()); %#ok<NASGU>
    lblMethod = uilabel(pgGrid, 'Text', [' ' char(ds.extractionMethod)], 'FontSize', 10, 'FontColor', [0.3 0.3 0.35]);

    % Row 3: Title
    uilabel(rGrid, 'Text', 'Title:');
    edtTitle = uieditfield(rGrid, 'text', 'Value', char(S.graph.title), 'ValueChangedFcn', @(~,~) onMetaChanged());

    % Row 4: X Label + X Scale
    uilabel(rGrid, 'Text', 'X Label / Scale:');
    xMetaGrid = uigridlayout(rGrid, [1, 2]);
    xMetaGrid.Padding = [0 0 0 0]; xMetaGrid.ColumnWidth = {'1x', 72};
    edtXLabel = uieditfield(xMetaGrid, 'text', 'Value', char(S.graph.axisLabels{1}), 'ValueChangedFcn', @(~,~) onMetaChanged());
    ddXScale  = uidropdown(xMetaGrid, 'Items', {'lin','log','norm'}, 'Value', validScale(S.graph.axisType{1}), 'ValueChangedFcn', @(~,~) onScaleChanged());

    % Row 5: Y Label + Y Scale
    uilabel(rGrid, 'Text', 'Y Label / Scale:');
    yMetaGrid = uigridlayout(rGrid, [1, 2]);
    yMetaGrid.Padding = [0 0 0 0]; yMetaGrid.ColumnWidth = {'1x', 72};
    edtYLabel = uieditfield(yMetaGrid, 'text', 'Value', char(S.graph.axisLabels{2}), 'ValueChangedFcn', @(~,~) onMetaChanged());
    ddYScale  = uidropdown(yMetaGrid, 'Items', {'lin','log','norm'}, 'Value', validScale(S.graph.axisType{2}), 'ValueChangedFcn', @(~,~) onScaleChanged());

    % Row 6: Reproject checkbox
    chkReproj = uicheckbox(rGrid, 'Text', 'Reproject curve data when Limits / Box change', 'Value', false);
    chkReproj.Layout.Row = 6; chkReproj.Layout.Column = [1 2];

    % Row 7: Axis Limits in display units
    limPanel = uipanel(rGrid, 'Title', sprintf('Axis Limits (display: X=%s, Y=%s)', ...
        unitDisplayTag(S.xMultPref, S.xUnitStr), unitDisplayTag(S.yMultPref, S.yUnitStr)));
    limPanel.Layout.Row = 7; limPanel.Layout.Column = [1 2];
    limGrid = uigridlayout(limPanel, [2, 4]);
    limGrid.Padding = [4 2 4 2]; limGrid.RowSpacing = 2; limGrid.ColumnSpacing = 4;
    limGrid.ColumnWidth = {34, '1x', 34, '1x'};
    uilabel(limGrid, 'Text', 'xMin');
    numXMin = uieditfield(limGrid, 'numeric', 'Value', S.graph.axisLimits(1)/S.xMultVal, 'ValueChangedFcn', @(~,~) onLimitsChanged());
    uilabel(limGrid, 'Text', 'xMax');
    numXMax = uieditfield(limGrid, 'numeric', 'Value', S.graph.axisLimits(2)/S.xMultVal, 'ValueChangedFcn', @(~,~) onLimitsChanged());
    uilabel(limGrid, 'Text', 'yMin');
    numYMin = uieditfield(limGrid, 'numeric', 'Value', S.graph.axisLimits(3)/S.yMultVal, 'ValueChangedFcn', @(~,~) onLimitsChanged());
    uilabel(limGrid, 'Text', 'yMax');
    numYMax = uieditfield(limGrid, 'numeric', 'Value', S.graph.axisLimits(4)/S.yMultVal, 'ValueChangedFcn', @(~,~) onLimitsChanged());

    % Row 8: Traces header
    lblTraces = uilabel(rGrid, 'Text', 'Traces (click row to select active trace, edit Label inline):', 'FontWeight', 'bold', 'FontSize', 10);
    lblTraces.Layout.Row = 8; lblTraces.Layout.Column = [1 2];

    % Row 9: Traces table
    tblTraces = uitable(rGrid, ...
        'ColumnName', {'Show', '#', 'Label', 'Pts'}, ...
        'ColumnFormat', {'logical', 'char', 'char', 'numeric'}, ...
        'ColumnEditable', [true, false, true, false], ...
        'ColumnWidth', {44, 34, 'auto', 48}, ...
        'RowName', {}, ...
        'CellEditCallback', @onTraceTableEdit, ...
        'CellSelectionCallback', @onTraceTableSelect);
    tblTraces.Layout.Row = 9; tblTraces.Layout.Column = [1 2];

    % Row 10: Trace action buttons (2x3 grid)
    tBtnGrid = uigridlayout(rGrid, [2, 3]);
    tBtnGrid.Layout.Row = 10; tBtnGrid.Layout.Column = [1 2];
    tBtnGrid.Padding = [0 0 0 0]; tBtnGrid.RowSpacing = 3; tBtnGrid.ColumnSpacing = 4;
    uibutton(tBtnGrid, 'push', 'Text', '+ New Trace',  'ButtonPushedFcn', @(~,~) onAddTrace());
    uibutton(tBtnGrid, 'push', 'Text', 'Delete Trace', 'ButtonPushedFcn', @(~,~) onDeleteTrace());
    uibutton(tBtnGrid, 'push', 'Text', 'Swap Labels',  'ButtonPushedFcn', @(~,~) onSwapLabels());
    uibutton(tBtnGrid, 'push', 'Text', 'Move Up',      'ButtonPushedFcn', @(~,~) onMoveTrace(-1));
    uibutton(tBtnGrid, 'push', 'Text', 'Move Down',    'ButtonPushedFcn', @(~,~) onMoveTrace(1));
    uibutton(tBtnGrid, 'push', 'Text', 'Sort Labels',  'ButtonPushedFcn', @(~,~) onSortLabelsByY());

    % Row 11: Persistence buttons
    saveGrid = uigridlayout(rGrid, [2, 2]);
    saveGrid.Layout.Row = 11; saveGrid.Layout.Column = [1 2];
    saveGrid.Padding = [0 0 0 0]; saveGrid.RowSpacing = 4; saveGrid.ColumnSpacing = 6;
    btnApply = uibutton(saveGrid, 'push', 'Text', 'Apply to Device', ...
        'BackgroundColor', [0.85 0.93 0.85], 'FontWeight', 'bold', 'ButtonPushedFcn', @(~,~) onApply(false));
    btnSaveDB = uibutton(saveGrid, 'push', 'Text', 'Save to AURAdb (.mat)', ...
        'BackgroundColor', [0.16 0.45 0.78], 'FontColor', 'w', 'FontWeight', 'bold', 'ButtonPushedFcn', @(~,~) onApply(true));
    btnDelGraph = uibutton(saveGrid, 'push', 'Text', 'Delete Graph...', ...
        'BackgroundColor', [0.96 0.84 0.84], 'FontColor', [0.55 0.05 0.05], 'ButtonPushedFcn', @(~,~) onDeleteGraph());
    btnDelGraph.Layout.Row = 2; btnDelGraph.Layout.Column = [1 2];
    %#ok<NASGU>

    % Attach mouse callbacks on figure
    edFig.WindowButtonMotionFcn = @onMouseMove;
    edFig.WindowButtonUpFcn = @onMouseUp;

    % Initial draw
    refreshTraceTable();
    redrawCanvas();
    if ~S.bg.hasBg && ~isempty(S.bg.errorMsg)
        shortMsg = strtrim(splitlines(S.bg.errorMsg));
        setStatus(['Data-only mode: ' shortMsg{1}]);
    end

    % Attach handle struct on appdata for programmatic verification/testing
    edFig.UserData = struct( ...
        'getState', @getState, ...
        'setMode', @(m) setMode(m, []), ...
        'trimAtX', @(side, xVal) applyTrimAtX(side, xVal), ...
        'addPointData', @(xVal, yVal) addPointInternal(xVal, yVal, false), ...
        'swapLeftAtX', @(t2, xVal) applySwapLeftAtX(t2, xVal), ...
        'setTraceLabel', @(idx, lbl) setTraceLabelInternal(idx, lbl), ...
        'setLimitsDisplay', @(lims, reproj) setLimitsInternal(lims, reproj), ...
        'undo', @onUndo, ...
        'redo', @onRedo, ...
        'apply', @() onApply(false), ...
        'getControlHandles', @() struct('btnApply', btnApply, 'btnSaveDB', btnSaveDB, ...
            'tblTraces', tblTraces, 'edtTitle', edtTitle, 'edtXLabel', edtXLabel, ...
            'edtYLabel', edtYLabel, 'ax', ax, 'lblStatus', lblStatus, 'numXMin', numXMin, ...
            'numXMax', numXMax, 'numYMin', numYMin, 'numYMax', numYMax, 'chkReproj', chkReproj));

    % ================= NESTED CALLBACKS =================

    function st = getState()
        st = S;
    end

    function pushUndo()
        S.undoStack{end+1} = struct('graph', snapshotGraph(S.graph), 'vis', S.visibleMask, 'act', S.activeTrace);
        if numel(S.undoStack) > 40
            S.undoStack(1) = [];
        end
        S.redoStack = {};
    end

    function onUndo()
        if isempty(S.undoStack), setStatus('Nothing to undo.'); return; end
        S.redoStack{end+1} = struct('graph', snapshotGraph(S.graph), 'vis', S.visibleMask, 'act', S.activeTrace);
        st = S.undoStack{end}; S.undoStack(end) = [];
        S.graph = st.graph; S.visibleMask = st.vis; S.activeTrace = min(st.act, max(1, numel(S.graph.plotData)));
        S.selectedPt = [];
        syncUiFromGraph();
        refreshTraceTable();
        redrawCanvas();
        setStatus('Undid last change.');
    end

    function onRedo()
        if isempty(S.redoStack), setStatus('Nothing to redo.'); return; end
        S.undoStack{end+1} = struct('graph', snapshotGraph(S.graph), 'vis', S.visibleMask, 'act', S.activeTrace);
        st = S.redoStack{end}; S.redoStack(end) = [];
        S.graph = st.graph; S.visibleMask = st.vis; S.activeTrace = min(st.act, max(1, numel(S.graph.plotData)));
        S.selectedPt = [];
        syncUiFromGraph();
        refreshTraceTable();
        redrawCanvas();
        setStatus('Redid change.');
    end

    function onReset()
        pushUndo();
        S.graph = snapshotGraph(S.origGraph);
        S.visibleMask = true(1, max(1, numel(S.graph.plotData)));
        S.activeTrace = 1;
        S.selectedPt = [];
        syncUiFromGraph();
        refreshTraceTable();
        redrawCanvas();
        setStatus('Reset to original saved graph.');
    end

    function setMode(mode, srcBtn)
        S.editMode = mode;
        for b = modeBtns
            if ~isempty(srcBtn)
                b.Value = (b == srcBtn);
            else
                b.Value = false;
            end
        end
        if isempty(srcBtn)
            idxMap = struct('navigate',1,'drag',2,'add',3,'boxdel',4,'trimleft',5,'trimright',6,'swapleft',7);
            if isfield(idxMap, mode), modeBtns(idxMap.(mode)).Value = true; end
        end
        % Disable calib box ROI when switching modes
        if btnCalibDrag.Value && ~strcmp(mode, 'navigate')
            btnCalibDrag.Value = false;
            toggleCalibDrag(false);
        end
        % Manage box delete ROI
        if ~isempty(S.boxRoi) && isvalid(S.boxRoi)
            delete(S.boxRoi); S.boxRoi = [];
        end
        if strcmp(mode, 'navigate')
            enableDefaultInteractivity(ax);
            setStatus('Navigate mode (zoom / pan).');
        elseif strcmp(mode, 'boxdel')
            disableDefaultInteractivity(ax);
            setStatus('Box Delete: drag a rectangle on the plot to delete active-trace points inside.');
            startBoxDelete();
        else
            disableDefaultInteractivity(ax);
            msgs = struct( ...
                'drag',      'Drag / Del Pt: click near a vertex on active trace to drag it; press Delete to remove.', ...
                'add',       'Add / Trace: click along the PDF curve to add points to the active trace.', ...
                'trimleft',  'Trim < Click: click the crossing X to delete all active-trace points left of it.', ...
                'trimright', 'Trim > Click: click the crossing X to delete all active-trace points right of it.', ...
                'swapleft',  'Split+Swap <X: click the crossing X to swap left tails with another trace.');
            setStatus(msgs.(mode));
        end
    end

    function startBoxDelete()
        if ~strcmp(S.editMode, 'boxdel'), return; end
        if exist('drawrectangle', 'file') ~= 2
            msg = 'Box Delete requires MATLAB Image Processing Toolbox. Use Drag / Del Pt or Trim instead.';
            setStatus(msg);
            if strcmpi(edFig.Visible, 'on')
                uialert(edFig, msg, 'Image Processing Toolbox Required');
            end
            setMode('navigate', btnNav);
            return;
        end
        try
            S.boxRoi = drawrectangle(ax, 'Color', [0.85 0.1 0.1], 'FaceAlpha', 0.15, 'Label', 'Delete box');
            pos = S.boxRoi.Position; % [x y w h] in axes coords
            if ~isempty(S.boxRoi) && isvalid(S.boxRoi), delete(S.boxRoi); end
            S.boxRoi = [];
            if isempty(pos) || pos(3) <= 0 || pos(4) <= 0
                setMode('navigate', btnNav); return;
            end
            tIdx = S.activeTrace;
            if tIdx >= 1 && tIdx <= numel(S.graph.plotData) && ~isempty(S.graph.plotData{tIdx})
                xy = S.graph.plotData{tIdx};
                [axX, axY] = dataToCanvas(xy(:,1), xy(:,2));
                inBox = axX >= pos(1) & axX <= pos(1)+pos(3) & axY >= pos(2) & axY <= pos(2)+pos(4);
                if any(inBox)
                    pushUndo();
                    xy(inBox, :) = [];
                    S.graph.plotData{tIdx} = xy;
                    S.selectedPt = [];
                    refreshTraceTable();
                    redrawCanvas();
                    setStatus(sprintf('Deleted %d point(s) from "%s".', sum(inBox), char(S.graph.dataLabels{tIdx})));
                else
                    setStatus('No active-trace points inside rectangle.');
                end
            end
        catch
        end
        setMode('navigate', btnNav);
    end

    function redrawCanvas()
        cla(ax);
        hold(ax, 'on');
        S.hImg = []; S.hCalib = []; S.hSel = [];
        S.hLines = gobjects(1, numel(S.graph.plotData));

        if S.bg.hasBg && chkShowPdf.Value && ~isempty(S.bg.img)
            S.hImg = image(ax, S.bg.img, 'AlphaData', sldOpacity.Value, ...
                'HitTest', 'on', 'ButtonDownFcn', @onCanvasClick);
            set(ax, 'YDir', 'reverse', 'XScale', 'linear', 'YScale', 'linear');
            axis(ax, 'image');
            xlim(ax, [1 size(S.bg.img, 2)]);
            ylim(ax, [1 size(S.bg.img, 1)]);
            if chkCalib.Value && numel(S.bg.axisBox) == 4
                b = S.bg.axisBox;
                S.hCalib = plot(ax, [b(1) b(2) b(2) b(1) b(1)], [b(3) b(3) b(4) b(4) b(3)], ...
                    '--', 'Color', [0 0.72 0], 'LineWidth', 1.4, 'PickableParts', 'none');
            end
            xlabel(ax, 'PDF pixel X');
            ylabel(ax, 'PDF pixel Y');
        else
            set(ax, 'YDir', 'normal');
            axis(ax, 'normal');
            if strcmpi(S.graph.axisType{1}, 'log'), ax.XScale = 'log'; else, ax.XScale = 'lin'; end
            if strcmpi(S.graph.axisType{2}, 'log'), ax.YScale = 'log'; else, ax.YScale = 'lin'; end
            lims = S.graph.axisLimits;
            if numel(lims) == 4
                xlim(ax, [lims(1)/S.xMultVal, lims(2)/S.xMultVal]);
                ylim(ax, [lims(3)/S.yMultVal, lims(4)/S.yMultVal]);
            end
            grid(ax, 'on');
            xlabel(ax, char(S.graph.axisLabels{1}));
            ylabel(ax, char(S.graph.axisLabels{2}));
            ax.ButtonDownFcn = @onCanvasClick;
        end

        % Plot traces
        legH = gobjects(0); legT = {};
        for ti = 1:numel(S.graph.plotData)
            if ti <= numel(S.visibleMask) && ~S.visibleMask(ti), continue; end
            xy = S.graph.plotData{ti};
            if isempty(xy), continue; end
            [px, py] = dataToCanvas(xy(:,1), xy(:,2));
            col = S.colors(mod(ti-1, size(S.colors,1))+1, :);
            if ti == S.activeTrace
                lw = 2.6; mk = 'o'; ms = 4.5;
            else
                lw = 1.5; mk = '.'; ms = 6;
            end
            lbl = '';
            if ti <= numel(S.graph.dataLabels), lbl = char(S.graph.dataLabels{ti}); end
            hL = plot(ax, px, py, ['-' mk], 'Color', col, 'LineWidth', lw, 'MarkerSize', ms, ...
                'DisplayName', lbl, 'UserData', ti, 'ButtonDownFcn', @onCanvasClick);
            S.hLines(ti) = hL;
            legH(end+1) = hL; %#ok<AGROW>
            legT{end+1} = lbl; %#ok<AGROW>
        end
        if ~isempty(S.selectedPt) && S.activeTrace <= numel(S.graph.plotData)
            xy = S.graph.plotData{S.activeTrace};
            if S.selectedPt >= 1 && S.selectedPt <= size(xy, 1)
                [spx, spy] = dataToCanvas(xy(S.selectedPt,1), xy(S.selectedPt,2));
                S.hSel = plot(ax, spx, spy, 's', 'MarkerSize', 10, 'MarkerEdgeColor', 'k', ...
                    'MarkerFaceColor', [1 0.85 0], 'LineWidth', 1.4, 'PickableParts', 'none');
            end
        end
        if ~isempty(legH)
            legend(ax, legH, legT, 'Location', 'best', 'Interpreter', 'none');
        else
            legend(ax, 'off');
        end
        title(ax, char(S.graph.title), 'Interpreter', 'none');
        if S.bg.hasBg && chkShowPdf.Value
            ax.ButtonDownFcn = @onCanvasClick;
        end
        hold(ax, 'off');
    end

    function updateOpacity()
        if ~isempty(S.hImg) && isvalid(S.hImg)
            S.hImg.AlphaData = sldOpacity.Value;
        end
    end

    function [px, py] = dataToCanvas(xSI, ySI)
        if S.bg.hasBg && chkShowPdf.Value && numel(S.bg.axisBox) == 4 && numel(S.graph.axisLimits) == 4
            b = S.bg.axisBox;
            lims = S.graph.axisLimits;
            if strcmpi(S.graph.axisType{1}, 'log') && lims(1) > 0 && lims(2) > 0
                xn = (log10(max(xSI, lims(1)*1e-6)) - log10(lims(1))) / (log10(lims(2)) - log10(lims(1)));
            else
                xn = (xSI - lims(1)) / max(lims(2) - lims(1), eps);
            end
            if strcmpi(S.graph.axisType{2}, 'log') && lims(3) > 0 && lims(4) > 0
                yn = (log10(max(ySI, lims(3)*1e-6)) - log10(lims(3))) / (log10(lims(4)) - log10(lims(3)));
            else
                yn = (ySI - lims(3)) / max(lims(4) - lims(3), eps);
            end
            px = b(1) + xn * (b(2) - b(1));
            py = b(3) - yn * (b(3) - b(4));
        else
            px = xSI / S.xMultVal;
            py = ySI / S.yMultVal;
        end
    end

    function [xSI, ySI] = canvasToData(px, py)
        if S.bg.hasBg && chkShowPdf.Value && numel(S.bg.axisBox) == 4 && numel(S.graph.axisLimits) == 4
            b = S.bg.axisBox;
            lims = S.graph.axisLimits;
            xn = (px - b(1)) / max(b(2) - b(1), eps);
            yn = (b(3) - py) / max(b(3) - b(4), eps);
            if strcmpi(S.graph.axisType{1}, 'log') && lims(1) > 0 && lims(2) > 0
                xSI = 10.^(log10(lims(1)) + xn * (log10(lims(2)) - log10(lims(1))));
            else
                xSI = lims(1) + xn * (lims(2) - lims(1));
            end
            if strcmpi(S.graph.axisType{2}, 'log') && lims(3) > 0 && lims(4) > 0
                ySI = 10.^(log10(lims(3)) + yn * (log10(lims(4)) - log10(lims(3))));
            else
                ySI = lims(3) + yn * (lims(4) - lims(3));
            end
        else
            xSI = px * S.xMultVal;
            ySI = py * S.yMultVal;
        end
    end

    function [px, py] = maybeSnapToInk(px, py)
        if ~chkSnap.Value || ~S.bg.hasBg || ~chkShowPdf.Value || isempty(S.bg.imgGray)
            return;
        end
        g = S.bg.imgGray;
        [H, W] = size(g);
        r = 6;
        c0 = max(1, round(px) - r); c1 = min(W, round(px) + r);
        r0 = max(1, round(py) - r); r1 = min(H, round(py) + r);
        patch = double(g(r0:r1, c0:c1));
        w = max(0, 190 - patch);
        if max(w(:)) > 40
            [CC, RR] = meshgrid(c0:c1, r0:r1);
            px = sum(CC(:) .* w(:)) / sum(w(:));
            py = sum(RR(:) .* w(:)) / sum(w(:));
        end
    end

    function onCanvasClick(~, ~)
        if strcmp(S.editMode, 'navigate') || strcmp(S.editMode, 'boxdel')
            return;
        end
        cp = ax.CurrentPoint;
        px = cp(1, 1); py = cp(1, 2);
        [xSI, ySI] = canvasToData(px, py);

        switch S.editMode
            case 'add'
                [px, py] = maybeSnapToInk(px, py);
                [xSI, ySI] = canvasToData(px, py);
                addPointInternal(xSI, ySI, true);

            case 'drag'
                tIdx = S.activeTrace;
                if tIdx < 1 || tIdx > numel(S.graph.plotData) || isempty(S.graph.plotData{tIdx}), return; end
                xy = S.graph.plotData{tIdx};
                [axX, axY] = dataToCanvas(xy(:,1), xy(:,2));
                xl = xlim(ax); yl = ylim(ax);
                dxn = (axX - px) / max(abs(xl(2)-xl(1)), eps);
                dyn = (axY - py) / max(abs(yl(2)-yl(1)), eps);
                [minD, bestPt] = min(hypot(dxn, dyn));
                if minD < 0.05
                    pushUndo();
                    S.selectedPt = bestPt;
                    S.draggingPt = true;
                    redrawCanvas();
                    setStatus(sprintf('Selected point #%d on "%s". Drag to move, Delete to remove.', bestPt, char(S.graph.dataLabels{tIdx})));
                else
                    S.selectedPt = [];
                    redrawCanvas();
                end

            case 'trimleft'
                applyTrimAtX('left', xSI);
            case 'trimright'
                applyTrimAtX('right', xSI);
            case 'swapleft'
                if numel(S.graph.plotData) < 2
                    setStatus('Need at least 2 traces to swap tails.'); return;
                end
                otherIdx = setdiff(1:numel(S.graph.plotData), S.activeTrace);
                otherNames = cellfun(@char, S.graph.dataLabels(otherIdx), 'UniformOutput', false);
                [sel, ok] = listdlg('PromptString', 'Swap left-of-click tail with:', ...
                    'SelectionMode', 'single', 'ListString', otherNames);
                if ok
                    applySwapLeftAtX(otherIdx(sel), xSI);
                end
        end
    end

    function onMouseMove(~, ~)
        cp = ax.CurrentPoint;
        if isempty(cp), return; end
        px = cp(1,1); py = cp(1,2);
        xl = xlim(ax); yl = ylim(ax);
        if px >= min(xl) && px <= max(xl) && py >= min(yl) && py <= max(yl)
            [xSI, ySI] = canvasToData(px, py);
            lblCursor.Text = sprintf('X = %.4g %s, Y = %.4g %s', ...
                xSI/S.xMultVal, unitDisplayTag(S.xMultPref, S.xUnitStr), ...
                ySI/S.yMultVal, unitDisplayTag(S.yMultPref, S.yUnitStr));
            if S.draggingPt && ~isempty(S.selectedPt) && S.activeTrace <= numel(S.graph.plotData)
                [psx, psy] = maybeSnapToInk(px, py);
                [nx, ny] = canvasToData(psx, psy);
                S.graph.plotData{S.activeTrace}(S.selectedPt, :) = [nx, ny];
                if ~isempty(S.hLines) && S.activeTrace <= numel(S.hLines) && isgraphics(S.hLines(S.activeTrace))
                    [lx, ly] = dataToCanvas(S.graph.plotData{S.activeTrace}(:,1), S.graph.plotData{S.activeTrace}(:,2));
                    S.hLines(S.activeTrace).XData = lx;
                    S.hLines(S.activeTrace).YData = ly;
                end
                if ~isempty(S.hSel) && isgraphics(S.hSel)
                    S.hSel.XData = psx; S.hSel.YData = psy;
                end
            end
        end
    end

    function onMouseUp(~, ~)
        if S.draggingPt
            S.draggingPt = false;
            if chkSortX.Value && S.activeTrace <= numel(S.graph.plotData) && ~isempty(S.graph.plotData{S.activeTrace})
                S.graph.plotData{S.activeTrace} = sortrows(S.graph.plotData{S.activeTrace}, 1);
            end
            redrawCanvas();
        end
    end

    function onKeyPress(~, evt)
        if strcmp(evt.Key, 'z') && any(strcmp(evt.Modifier, 'control'))
            onUndo();
        elseif strcmp(evt.Key, 'y') && any(strcmp(evt.Modifier, 'control'))
            onRedo();
        elseif (strcmp(evt.Key, 'delete') || strcmp(evt.Key, 'backspace')) && ~isempty(S.selectedPt)
            tIdx = S.activeTrace;
            if tIdx >= 1 && tIdx <= numel(S.graph.plotData)
                xy = S.graph.plotData{tIdx};
                if S.selectedPt >= 1 && S.selectedPt <= size(xy, 1)
                    pushUndo();
                    xy(S.selectedPt, :) = [];
                    S.graph.plotData{tIdx} = xy;
                    S.selectedPt = [];
                    refreshTraceTable();
                    redrawCanvas();
                    setStatus('Deleted selected vertex.');
                end
            end
        end
    end

    function addPointInternal(xSI, ySI, doPush)
        if doPush, pushUndo(); end
        if isempty(S.graph.plotData)
            S.graph.plotData = {[xSI, ySI]};
            S.graph.dataLabels = {'Trace_1'};
            S.visibleMask = true;
            S.activeTrace = 1;
        else
            tIdx = min(max(1, S.activeTrace), numel(S.graph.plotData));
            xy = S.graph.plotData{tIdx};
            xy = [xy; xSI, ySI];
            if chkSortX.Value
                xy = sortrows(xy, 1);
            end
            S.graph.plotData{tIdx} = xy;
        end
        refreshTraceTable();
        redrawCanvas();
        setStatus(sprintf('Added point (%.4g, %.4g) to "%s".', xSI/S.xMultVal, ySI/S.yMultVal, char(S.graph.dataLabels{S.activeTrace})));
    end

    function applyTrimAtX(side, xCutSI)
        tIdx = S.activeTrace;
        if tIdx < 1 || tIdx > numel(S.graph.plotData) || isempty(S.graph.plotData{tIdx}), return; end
        xy = S.graph.plotData{tIdx};
        if strcmp(side, 'left')
            kill = xy(:, 1) < xCutSI;
        else
            kill = xy(:, 1) > xCutSI;
        end
        if ~any(kill)
            setStatus('No points to trim on that side of click.'); return;
        end
        pushUndo();
        xy(kill, :) = [];
        S.graph.plotData{tIdx} = xy;
        S.selectedPt = [];
        refreshTraceTable();
        redrawCanvas();
        setStatus(sprintf('Trimmed %d point(s) (%s of X=%.4g %s) from "%s".', ...
            sum(kill), side, xCutSI/S.xMultVal, unitDisplayTag(S.xMultPref, S.xUnitStr), char(S.graph.dataLabels{tIdx})));
    end

    function applySwapLeftAtX(t2, xCutSI)
        t1 = S.activeTrace;
        if t1 == t2 || t1 > numel(S.graph.plotData) || t2 > numel(S.graph.plotData), return; end
        A = S.graph.plotData{t1};
        B = S.graph.plotData{t2};
        aL = A(A(:,1) < xCutSI, :); aR = A(A(:,1) >= xCutSI, :);
        bL = B(B(:,1) < xCutSI, :); bR = B(B(:,1) >= xCutSI, :);
        pushUndo();
        S.graph.plotData{t1} = sortrows([bL; aR], 1);
        S.graph.plotData{t2} = sortrows([aL; bR], 1);
        refreshTraceTable();
        redrawCanvas();
        setStatus(sprintf('Swapped < X=%.4g tails between "%s" and "%s".', ...
            xCutSI/S.xMultVal, char(S.graph.dataLabels{t1}), char(S.graph.dataLabels{t2})));
    end

    function toggleCalibDrag(enable)
        if ~S.bg.hasBg || ~chkShowPdf.Value
            btnCalibDrag.Value = false;
            setStatus('Attach/show a PDF background first to edit the calibration box.');
            return;
        end
        if ~isempty(S.calibRoi) && isvalid(S.calibRoi)
            delete(S.calibRoi); S.calibRoi = [];
        end
        if enable
            if exist('drawrectangle', 'file') ~= 2
                btnCalibDrag.Value = false;
                msg = 'Interactive calibration box dragging requires MATLAB Image Processing Toolbox. Adjust numeric Axis Limits or edit plotBox directly.';
                setStatus(msg);
                if strcmpi(edFig.Visible, 'on')
                    uialert(edFig, msg, 'Image Processing Toolbox Required');
                end
                return;
            end
            b = S.bg.axisBox; % [colL colR rowB rowT]
            pos = [b(1), b(4), b(2)-b(1), b(3)-b(4)];
            S.calibRoi = drawrectangle(ax, 'Position', pos, 'Color', [0 0.72 0], 'FaceAlpha', 0.05);
            addlistener(S.calibRoi, 'ROIMoved', @(~, ~) onCalibBoxMoved());
            setStatus('Drag green calibration box edges/corners to align with the PDF plot frame.');
        else
            redrawCanvas();
        end
    end

    function onCalibBoxMoved()
        if isempty(S.calibRoi) || ~isvalid(S.calibRoi), return; end
        oldBox = S.bg.axisBox;
        oldLims = S.graph.axisLimits;
        oldPxCache = {};
        if chkReproj.Value
            for ti = 1:numel(S.graph.plotData)
                xy = S.graph.plotData{ti};
                [px, py] = dataToCanvasWith(xy(:,1), xy(:,2), oldBox, oldLims);
                oldPxCache{ti} = [px, py]; %#ok<AGROW>
            end
        end
        pos = S.calibRoi.Position;
        S.bg.axisBox = [pos(1), pos(1)+pos(3), pos(2)+pos(4), pos(2)];
        % Update dataSource.plotBox in PDF points
        sc = S.bg.dpi / 72.0;
        x0 = S.bg.cropX0 + (S.bg.axisBox(1) - 1) / sc;
        x1 = S.bg.cropX0 + (S.bg.axisBox(2) - 1) / sc;
        y0 = S.bg.cropY0 + (S.bg.axisBox(4) - 1) / sc;
        y1 = S.bg.cropY0 + (S.bg.axisBox(3) - 1) / sc;
        S.graph.dataSource.plotBox = round([x0, y0, x1, y1], 2);

        if chkReproj.Value
            pushUndo();
            for ti = 1:numel(oldPxCache)
                pxy = oldPxCache{ti};
                [nx, ny] = canvasToData(pxy(:,1), pxy(:,2));
                S.graph.plotData{ti} = [nx, ny];
            end
        end
        setStatus('Updated calibration box & plotBox.');
    end

    function [px, py] = dataToCanvasWith(xSI, ySI, b, lims)
        if strcmpi(S.graph.axisType{1}, 'log') && lims(1) > 0 && lims(2) > 0
            xn = (log10(max(xSI, lims(1)*1e-6)) - log10(lims(1))) / (log10(lims(2)) - log10(lims(1)));
        else
            xn = (xSI - lims(1)) / max(lims(2) - lims(1), eps);
        end
        if strcmpi(S.graph.axisType{2}, 'log') && lims(3) > 0 && lims(4) > 0
            yn = (log10(max(ySI, lims(3)*1e-6)) - log10(lims(3))) / (log10(lims(4)) - log10(lims(3)));
        else
            yn = (ySI - lims(3)) / max(lims(4) - lims(3), eps);
        end
        px = b(1) + xn * (b(2) - b(1));
        py = b(3) - yn * (b(3) - b(4));
    end

    function onMetaChanged()
        if S.updatingUi, return; end
        pushUndo();
        S.graph.title = edtTitle.Value;
        S.graph.axisLabels{1} = edtXLabel.Value;
        S.graph.axisLabels{2} = edtYLabel.Value;
        redrawCanvas();
        setStatus('Updated metadata.');
    end

    function onScaleChanged()
        if S.updatingUi, return; end
        pushUndo();
        oldLims = S.graph.axisLimits;
        oldAxType = S.graph.axisType;
        oldPxCache = {};
        if chkReproj.Value && S.bg.hasBg
            for ti = 1:numel(S.graph.plotData)
                xy = S.graph.plotData{ti};
                [px, py] = dataToCanvasWith(xy(:,1), xy(:,2), S.bg.axisBox, oldLims);
                oldPxCache{ti} = [px, py]; %#ok<AGROW>
            end
        end
        S.graph.axisType = {ddXScale.Value, ddYScale.Value};
        if chkReproj.Value && S.bg.hasBg && ~isequal(oldAxType, S.graph.axisType)
            for ti = 1:numel(oldPxCache)
                pxy = oldPxCache{ti};
                [nx, ny] = canvasToData(pxy(:,1), pxy(:,2));
                S.graph.plotData{ti} = [nx, ny];
            end
        end
        redrawCanvas();
        setStatus('Updated axis scale.');
    end

    function onLimitsChanged()
        if S.updatingUi, return; end
        newLimsDisplay = [numXMin.Value, numXMax.Value, numYMin.Value, numYMax.Value];
        setLimitsInternal(newLimsDisplay, chkReproj.Value);
    end

    function setLimitsInternal(newLimsDisplay, doReproj)
        if any(~isfinite(newLimsDisplay)) || newLimsDisplay(2) <= newLimsDisplay(1) || newLimsDisplay(4) <= newLimsDisplay(3)
            setStatus('Invalid axis limits (must satisfy max > min).');
            return;
        end
        oldLims = S.graph.axisLimits;
        oldPxCache = {};
        if doReproj && S.bg.hasBg
            for ti = 1:numel(S.graph.plotData)
                xy = S.graph.plotData{ti};
                [px, py] = dataToCanvasWith(xy(:,1), xy(:,2), S.bg.axisBox, oldLims);
                oldPxCache{ti} = [px, py]; %#ok<AGROW>
            end
        end
        pushUndo();
        S.graph.axisLimits = [newLimsDisplay(1)*S.xMultVal, newLimsDisplay(2)*S.xMultVal, ...
                              newLimsDisplay(3)*S.yMultVal, newLimsDisplay(4)*S.yMultVal];
        if doReproj && S.bg.hasBg
            for ti = 1:numel(oldPxCache)
                pxy = oldPxCache{ti};
                [nx, ny] = canvasToData(pxy(:,1), pxy(:,2));
                S.graph.plotData{ti} = [nx, ny];
            end
            setStatus('Axis limits updated & curve data reprojected.');
        else
            setStatus('Axis limits updated (curve data unchanged).');
        end
        syncUiFromGraph();
        redrawCanvas();
    end

    function syncUiFromGraph()
        S.updatingUi = true;
        edtTitle.Value = char(S.graph.title);
        edtXLabel.Value = char(S.graph.axisLabels{1});
        edtYLabel.Value = char(S.graph.axisLabels{2});
        ddXScale.Value = validScale(S.graph.axisType{1});
        ddYScale.Value = validScale(S.graph.axisType{2});
        if numel(S.graph.axisLimits) == 4
            numXMin.Value = S.graph.axisLimits(1)/S.xMultVal;
            numXMax.Value = S.graph.axisLimits(2)/S.xMultVal;
            numYMin.Value = S.graph.axisLimits(3)/S.yMultVal;
            numYMax.Value = S.graph.axisLimits(4)/S.yMultVal;
        end
        S.updatingUi = false;
    end

    function refreshTraceTable()
        n = numel(S.graph.plotData);
        if numel(S.visibleMask) ~= n
            vm = true(1, n);
            m = min(numel(S.visibleMask), n);
            vm(1:m) = S.visibleMask(1:m);
            S.visibleMask = vm;
        end
        data = cell(n, 4);
        for ti = 1:n
            data{ti, 1} = logical(S.visibleMask(ti));
            if ti == S.activeTrace
                data{ti, 2} = ['>' num2str(ti)];
            else
                data{ti, 2} = num2str(ti);
            end
            lbl = '';
            if ti <= numel(S.graph.dataLabels), lbl = char(S.graph.dataLabels{ti}); end
            data{ti, 3} = lbl;
            data{ti, 4} = size(S.graph.plotData{ti}, 1);
        end
        tblTraces.Data = data;
    end

    function onTraceTableSelect(~, evt)
        if isempty(evt.Indices), return; end
        row = evt.Indices(1, 1);
        if row >= 1 && row <= numel(S.graph.plotData) && row ~= S.activeTrace
            S.activeTrace = row;
            S.selectedPt = [];
            refreshTraceTable();
            redrawCanvas();
            setStatus(sprintf('Active trace: #%d "%s"', row, char(S.graph.dataLabels{row})));
        end
    end

    function onTraceTableEdit(~, evt)
        row = evt.Indices(1); col = evt.Indices(2);
        if col == 1
            S.visibleMask(row) = logical(evt.NewData);
            redrawCanvas();
        elseif col == 3
            setTraceLabelInternal(row, strtrim(char(evt.NewData)));
        end
    end

    function setTraceLabelInternal(row, newLbl)
        if row < 1 || row > numel(S.graph.dataLabels), return; end
        pushUndo();
        S.graph.dataLabels{row} = newLbl;
        refreshTraceTable();
        redrawCanvas();
        setStatus(sprintf('Renamed trace #%d -> "%s".', row, newLbl));
    end

    function onAddTrace()
        pushUndo();
        n = numel(S.graph.plotData) + 1;
        S.graph.plotData{n} = zeros(0, 2);
        S.graph.dataLabels{n} = sprintf('Trace_%d', n);
        S.visibleMask(n) = true;
        S.activeTrace = n;
        S.selectedPt = [];
        refreshTraceTable();
        setMode('add', btnAdd);
        setStatus(sprintf('Created "Trace_%d". Click along the curve to add points.', n));
    end

    function onDeleteTrace()
        if numel(S.graph.plotData) <= 1
            setStatus('Cannot delete the last remaining trace (use Delete Graph instead).'); return;
        end
        pushUndo();
        t = S.activeTrace;
        lbl = char(S.graph.dataLabels{t});
        S.graph.plotData(t) = [];
        S.graph.dataLabels(t) = [];
        S.visibleMask(t) = [];
        S.activeTrace = min(t, numel(S.graph.plotData));
        S.selectedPt = [];
        refreshTraceTable();
        redrawCanvas();
        setStatus(sprintf('Deleted trace "%s".', lbl));
    end

    function onMoveTrace(delta)
        t = S.activeTrace;
        nt = t + delta;
        if nt < 1 || nt > numel(S.graph.plotData), return; end
        pushUndo();
        ord = 1:numel(S.graph.plotData);
        ord([t nt]) = ord([nt t]);
        S.graph.plotData = S.graph.plotData(ord);
        S.graph.dataLabels = S.graph.dataLabels(ord);
        S.visibleMask = S.visibleMask(ord);
        S.activeTrace = nt;
        refreshTraceTable();
        redrawCanvas();
    end

    function onSwapLabels()
        if numel(S.graph.dataLabels) < 2, return; end
        otherIdx = setdiff(1:numel(S.graph.dataLabels), S.activeTrace);
        otherNames = cellfun(@char, S.graph.dataLabels(otherIdx), 'UniformOutput', false);
        [sel, ok] = listdlg('PromptString', sprintf('Swap label "%s" with:', char(S.graph.dataLabels{S.activeTrace})), ...
            'SelectionMode', 'single', 'ListString', otherNames);
        if ok
            t2 = otherIdx(sel);
            pushUndo();
            tmp = S.graph.dataLabels{S.activeTrace};
            S.graph.dataLabels{S.activeTrace} = S.graph.dataLabels{t2};
            S.graph.dataLabels{t2} = tmp;
            refreshTraceTable();
            redrawCanvas();
            setStatus('Swapped trace labels.');
        end
    end

    function onSortLabelsByY()
        n = numel(S.graph.plotData);
        if n < 2, return; end
        medY = zeros(1, n);
        for ti = 1:n
            p = S.graph.plotData{ti};
            if isempty(p), medY(ti) = -inf; continue; end
            xm = max(p(:,1));
            hi = p(:,1) >= 0.5*xm;
            if ~any(hi), hi = true(size(p,1),1); end
            medY(ti) = median(p(hi,2));
        end
        [~, ord] = sort(medY, 'descend');
        pushUndo();
        S.graph.plotData = S.graph.plotData(ord);
        S.graph.dataLabels = S.graph.dataLabels(ord);
        S.visibleMask = S.visibleMask(ord);
        S.activeTrace = 1;
        refreshTraceTable();
        redrawCanvas();
        setStatus('Sorted traces top-to-bottom by upper-half median Y.');
    end

    function onAttachPdf()
        [fn, fp] = uigetfile('*.pdf', 'Select source datasheet PDF');
        if isequal(fn, 0), return; end
        fullPdf = fullfile(fp, fn);
        rememberDatasheetDir(fp);
        S.bg.pdfPath = fullPdf;
        S.graph.dataSource.pdfFile = fn;
        S.graph.dataSource.type = 'datasheet';
        if isempty(S.graph.dataSource.page), S.graph.dataSource.page = spnPage.Value; end
        if numel(S.graph.dataSource.plotBox) ~= 4
            S.graph.dataSource.plotBox = [70, 120, 480, 400];
        end
        try
            S.bg = renderPdfRegion(S.bg, fullPdf, round(S.graph.dataSource.page), S.graph.dataSource.plotBox, S.pyExe);
            S.bg.errorMsg = '';
            chkShowPdf.Value = true;
            lblPdf.Text = formatPdfBanner(S.bg, S.graph.dataSource);
            redrawCanvas();
            setStatus('Attached PDF. Use "Edit Box" to align the green frame to the plot.');
        catch e
            S.bg.errorMsg = e.message;
            setStatus(['PDF render failed: ' e.message]);
            if strcmpi(edFig.Visible, 'on')
                uialert(edFig, e.message, 'PDF Background Unavailable');
            end
        end
    end

    function onPageChanged()
        if isempty(S.bg.pdfPath) || ~isfile(S.bg.pdfPath), return; end
        pg = round(spnPage.Value);
        S.graph.dataSource.page = pg;
        if numel(S.graph.dataSource.plotBox) ~= 4
            S.graph.dataSource.plotBox = [70, 120, 480, 400];
        end
        try
            S.bg = renderPdfRegion(S.bg, S.bg.pdfPath, pg, S.graph.dataSource.plotBox, S.pyExe);
            S.bg.errorMsg = '';
            chkShowPdf.Value = true;
            lblPdf.Text = formatPdfBanner(S.bg, S.graph.dataSource);
            redrawCanvas();
            setStatus(sprintf('Loaded PDF page %d.', pg));
        catch e
            S.bg.errorMsg = e.message;
            setStatus(['PDF reload failed: ' e.message]);
            if strcmpi(edFig.Visible, 'on')
                uialert(edFig, e.message, 'PDF Background Unavailable');
            end
        end
    end

    function onApply(saveToDisk)
        edited = buildComponentPlotData(S.compObj, S.graph, true);
        S.compObj.replaceGraph(S.graphIdx, edited);
        S.graph = snapshotGraph(edited);
        S.origGraph = snapshotGraph(edited);
        lblMethod.Text = [' ' char(S.graph.dataSource.extractionMethod)];
        if ~isempty(S.onUpdate)
            try, S.onUpdate(edited); catch, end
        end
        if saveToDisk
            try
                saveComponentGraphsToDB(S.compObj, 'manual');
                setStatus(sprintf('Saved "%s" to AURAdb (backup created, tagged +manual).', char(S.compObj.partNumber)));
            catch e
                setStatus(['DB save error: ' e.message]);
                if strcmpi(edFig.Visible, 'on')
                    uialert(edFig, e.message, 'Save to AURAdb Failed');
                end
            end
        else
            setStatus(sprintf('Applied changes to %s in memory (tagged +manual).', char(S.compObj.partNumber)));
        end
    end

    function onDeleteGraph()
        ansStr = uiconfirm(edFig, sprintf('Delete graph #%d ("%s") from %s?', S.graphIdx, char(S.graph.title), char(S.compObj.partNumber)), ...
            'Delete Graph', 'Options', {'Delete (Memory)', 'Delete & Save DB', 'Cancel'}, 'DefaultOption', 3);
        if strcmp(ansStr, 'Cancel'), return; end
        gs = S.compObj.graphs;
        if S.graphIdx <= numel(gs)
            gs(S.graphIdx) = [];
            S.compObj.setGraphs(gs);
        end
        if strcmp(ansStr, 'Delete & Save DB')
            try
                saveComponentGraphsToDB(S.compObj, 'manual_del');
            catch e
                setStatus(['DB save error: ' e.message]);
                if strcmpi(edFig.Visible, 'on')
                    uialert(edFig, e.message, 'Save to AURAdb Failed');
                end
                return;
            end
        end
        if ~isempty(S.onUpdate)
            try, S.onUpdate([]); catch, end
        end
        onClose();
    end

    function setStatus(msg)
        lblStatus.Text = msg;
    end

    function onClose(~, ~)
        if ~isempty(S.bg.tempPng) && isfile(S.bg.tempPng)
            try, delete(S.bg.tempPng); catch, end
        end
        delete(edFig);
    end
end

% ================= LOCAL HELPER FUNCTIONS =================

function snap = snapshotGraph(g)
    snap = struct( ...
        'title', char(g.title), ...
        'axisLabels', {g.axisLabels}, ...
        'axisType', {g.axisType}, ...
        'SIUnits', {g.SIUnits}, ...
        'plotData', {g.plotData}, ...
        'dataLabels', {g.dataLabels}, ...
        'testConditions', {g.testConditions}, ...
        'axisLimits', double(g.axisLimits(:))', ...
        'dataSource', normalizeDataSource(g.dataSource));
end

function cpd = buildComponentPlotData(compObj, snap, tagManual)
    cpd = smps.components.componentPlotData(compObj);
    cpd.title = snap.title;
    cpd.axisLabels = snap.axisLabels;
    cpd.axisType = snap.axisType;
    cpd.SIUnits = snap.SIUnits;
    cpd.plotData = snap.plotData;
    cpd.dataLabels = snap.dataLabels;
    cpd.testConditions = snap.testConditions;
    cpd.axisLimits = snap.axisLimits;
    ds = normalizeDataSource(snap.dataSource);
    if tagManual
        m = char(ds.extractionMethod);
        if isempty(m), m = 'unknown'; end
        if ~contains(m, 'manual', 'IgnoreCase', true)
            ds.extractionMethod = [m '+manual'];
        end
    end
    cpd.dataSource = ds;
end

function ds = normalizeDataSource(raw)
    ds = struct('type', 'unknown', 'pdfFile', '', 'sha256', '', ...
        'page', [], 'plotBox', [], 'figureId', '', 'extractionMethod', '');
    if isstruct(raw)
        fns = fieldnames(ds);
        for i = 1:numel(fns)
            if isfield(raw, fns{i}) && ~isempty(raw.(fns{i}))
                ds.(fns{i}) = raw.(fns{i});
            end
        end
    end
end

function lims = inferAxisLimits(g)
    xs = []; ys = [];
    for i = 1:numel(g.plotData)
        p = g.plotData{i};
        if ~isempty(p)
            xs = [xs; p(:,1)]; %#ok<AGROW>
            ys = [ys; p(:,2)]; %#ok<AGROW>
        end
    end
    if isempty(xs)
        lims = [0 1 0 1];
    else
        x0 = min(xs); x1 = max(xs); y0 = min(ys); y1 = max(ys);
        if x1 == x0, x1 = x0 + 1; end
        if y1 == y0, y1 = y0 + 1; end
        lims = [x0 x1 y0 y1];
    end
end

function s = validScale(v)
    v = lower(strtrim(char(v)));
    if ismember(v, {'lin','log','norm'})
        s = v;
    else
        s = 'lin';
    end
end

function d = getNumericDefault(v, def)
    if isnumeric(v) && ~isempty(v) && isfinite(v(1))
        d = double(v(1));
    else
        d = def;
    end
end

function tag = unitDisplayTag(pref, u)
    tag = [pref u];
    if isempty(tag), tag = 'SI'; end
end

function txt = formatPdfBanner(bg, ds)
    if bg.hasBg
        [~, fn, ext] = fileparts(bg.pdfPath);
        txt = sprintf('PDF: %s%s  (%d DPI)', fn, ext, bg.dpi);
    elseif ~isempty(ds.pdfFile)
        txt = sprintf('PDF not found: %s (data-only mode)', char(ds.pdfFile));
    else
        txt = 'No PDF linked (data-only mode)';
    end
end

function pyExe = resolvePythonExe(explicitPy)
    if ~isempty(explicitPy)
        pyExe = char(explicitPy);
        return;
    end
    prefPy = '';
    if ispref('AURAdb', 'PythonExe')
        prefPy = char(getpref('AURAdb', 'PythonExe', ''));
    end
    if ~isempty(prefPy) && isRunnablePython(prefPy)
        pyExe = prefPy; return;
    end
    envPy = getenv('AURA_PYTHON');
    if ~isempty(envPy) && isRunnablePython(envPy)
        pyExe = envPy; return;
    end
    try
        pe = pyenv;
        peExe = char(pe.Executable);
        if ~isempty(peExe) && isfile(peExe)
            pyExe = peExe; return;
        end
    catch
    end
    for cand = {'python3', 'python'}
        if isRunnablePython(cand{1})
            pyExe = cand{1}; return;
        end
    end
    pyExe = '';
end

function tf = isRunnablePython(cmd)
    tf = false;
    if isempty(cmd), return; end
    if contains(cmd, filesep) && ~isfile(cmd), return; end
    try
        [st, ~] = system(sprintf('"%s" --version', cmd));
        tf = (st == 0);
    catch
        tf = false;
    end
end

function rememberDatasheetDir(dirPath)
    dirs = {};
    if ispref('AURAdb', 'DatasheetDirs')
        dirs = getpref('AURAdb', 'DatasheetDirs', {});
    end
    if ~iscell(dirs), dirs = cellstr(dirs); end
    if ~any(strcmpi(dirs, dirPath))
        dirs = [{dirPath}, dirs];
        setpref('AURAdb', 'DatasheetDirs', dirs);
    end
end

function pdfPath = resolvePdfPath(pdfFile, explicitPath, explicitDir)
    pdfPath = '';
    if ~isempty(explicitPath) && isfile(explicitPath)
        pdfPath = explicitPath; return;
    end
    if isempty(pdfFile), return; end

    searchDirs = {};
    if ~isempty(explicitDir), searchDirs{end+1} = char(explicitDir); end
    envDir = getenv('AURA_DATASHEET_DIR');
    if ~isempty(envDir) && isfolder(envDir) && ~any(strcmpi(searchDirs, envDir))
        searchDirs{end+1} = envDir;
    end
    if ispref('AURAdb', 'DatasheetDirs')
        cached = getpref('AURAdb', 'DatasheetDirs', {});
        if iscell(cached)
            for i = 1:numel(cached)
                if isfolder(cached{i}) && ~any(strcmpi(searchDirs, cached{i}))
                    searchDirs{end+1} = cached{i}; %#ok<AGROW>
                end
            end
        end
    end
    defaultUserDir = fullfile(userpath, 'SMPSToolbox', 'AURAdb', 'datasheets');
    if isfolder(defaultUserDir) && ~any(strcmpi(searchDirs, defaultUserDir))
        searchDirs{end+1} = defaultUserDir;
    end
    curDir = pwd;
    if ~any(strcmpi(searchDirs, curDir))
        searchDirs{end+1} = curDir;
    end

    for i = 1:numel(searchDirs)
        cand = fullfile(searchDirs{i}, char(pdfFile));
        if isfile(cand)
            pdfPath = cand; return;
        end
    end
end

function saveComponentGraphsToDB(compObj, tagSuffix)
    clsName = class(compObj);
    if isa(compObj, 'smps.components.transistor')
        db = smps.databases.transistorDB();
        comps = db.transistors;
    elseif isa(compObj, 'smps.components.capacitor')
        db = smps.databases.capacitorDB();
        comps = db.capacitors;
    else
        error('AURAdb:UnsupportedComponentClass', ...
            'Saving to AURAdb is currently supported for transistor and capacitor components (got %s).', clsName);
    end

    typeCls = class(db.componentType);
    dbRoot = fullfile(userpath, 'SMPSToolbox', 'AURAdb');
    dbFile = fullfile(dbRoot, [typeCls 'DB'], [typeCls 's.mat']);
    bkpDir = fullfile(dbRoot, 'backups');
    if ~isfolder(bkpDir), mkdir(bkpDir); end
    ts = datestr(now, 'yyyymmdd_HHMMSS'); %#ok<TNOW1,DATST>
    if isfile(dbFile)
        copyfile(dbFile, fullfile(bkpDir, sprintf('%ss_%s_%s.mat', typeCls, tagSuffix, ts)));
    end

    pns = arrayfun(@(x) char(x.partNumber), comps, 'UniformOutput', false);
    dIdx = find(strcmpi(pns, char(compObj.partNumber)), 1);
    if ~isempty(dIdx)
        targetComp = comps(dIdx);
        srcGs = compObj.graphs;
        if isempty(srcGs)
            rebound = smps.components.componentPlotData.empty();
        else
            rebound = smps.components.componentPlotData.empty(1, 0);
            for gi = 1:numel(srcGs)
                rebound(end+1) = buildComponentPlotData(targetComp, snapshotGraph(srcGs(gi)), false); %#ok<AGROW>
            end
        end
        targetComp.setGraphs(rebound);
        db.modified = 1;
    else
        db.add(compObj);
    end
    db.saveDB(1);
end

function bg = renderPdfRegion(bg, pdfPath, pageNum, plotBoxPt, pyExe)
    if isempty(pyExe)
        error('AURAdb:PythonNotFound', ...
            ['PDF background rendering requires Python 3 with PyMuPDF (pip install pymupdf). ' ...
             'Configure via setpref(''AURAdb'',''PythonExe'',''/path/to/python''), ' ...
             'set env var AURA_PYTHON, or pass ''PythonExe''. Data-only editing remains available.']);
    end
    if ~isempty(bg.tempPng) && isfile(bg.tempPng)
        try, delete(bg.tempPng); catch, end
    end
    tempPng = [tempname '.png'];
    tempPy = [tempname '.py'];
    pyClean = onCleanup(@() deleteIfExistsSafe(tempPy));
    pad = bg.padPt; % [left top right bottom]
    pyLines = {
        'import sys, json'
        'try:'
        '    import pymupdf'
        'except ImportError:'
        '    print("AURA_PYMUPDF_MISSING")'
        '    sys.exit(42)'
        'doc = pymupdf.open(sys.argv[1])'
        'pg_idx = int(sys.argv[2])'
        'if not (0 <= pg_idx < len(doc)):'
        '    print(f"Page {pg_idx + 1} out of range (1..{len(doc)})")'
        '    sys.exit(43)'
        'page = doc[pg_idx]'
        'x0, y0, x1, y1 = [float(v) for v in sys.argv[3:7]]'
        'pL, pT, pR, pB = [float(v) for v in sys.argv[7:11]]'
        'dpi = int(sys.argv[11])'
        'out_png = sys.argv[12]'
        'cx0, cy0 = max(0.0, x0 - pL), max(0.0, y0 - pT)'
        'cx1, cy1 = min(page.rect.width, x1 + pR), min(page.rect.height, y1 + pB)'
        'clip = pymupdf.Rect(cx0, cy0, cx1, cy1)'
        'pix = page.get_pixmap(dpi=dpi, clip=clip, alpha=False)'
        'pix.save(out_png)'
        's = dpi / 72.0'
        'print(json.dumps({"axisBox": [(x0 - cx0) * s + 1, (x1 - cx0) * s + 1, (y1 - cy0) * s + 1, (y0 - cy0) * s + 1], "cx0": cx0, "cy0": cy0}))'
    };
    fid = fopen(tempPy, 'w', 'n', 'UTF-8');
    assert(fid > 0, 'AURAdb:PdfRenderFailed', 'Could not create temporary helper script: %s', tempPy);
    fprintf(fid, '%s\n', pyLines{:});
    fclose(fid);

    cmd = sprintf('"%s" "%s" "%s" %d %.4f %.4f %.4f %.4f %.1f %.1f %.1f %.1f %d "%s"', ...
        pyExe, tempPy, pdfPath, pageNum - 1, ...
        plotBoxPt(1), plotBoxPt(2), plotBoxPt(3), plotBoxPt(4), ...
        pad(1), pad(2), pad(3), pad(4), bg.dpi, tempPng);
    [status, out] = system(cmd);
    if contains(out, 'AURA_PYMUPDF_MISSING')
        deleteIfExistsSafe(tempPng);
        error('AURAdb:PyMuPDFNotInstalled', ...
            ['Python was found (%s), but PyMuPDF is not installed.\n' ...
             'Install it with:\n  "%s" -m pip install pymupdf\n' ...
             'or point AURAdb to another Python via setpref(''AURAdb'',''PythonExe'',...).'], ...
            pyExe, pyExe);
    elseif status ~= 0
        deleteIfExistsSafe(tempPng);
        if ~isRunnablePython(pyExe)
            error('AURAdb:PythonNotFound', ...
                ['Configured Python executable could not be run: "%s".\n' ...
                 'Install Python 3 + PyMuPDF (pip install pymupdf) or update setpref(''AURAdb'',''PythonExe'',...).'], pyExe);
        end
        error('AURAdb:PdfRenderFailed', 'PyMuPDF render failed:\n%s', strtrim(out));
    end
    clear pyClean;
    linesOut = strtrim(splitlines(strtrim(out)));
    info = jsondecode(linesOut{end});
    img = imread(tempPng);
    bg.img = img;
    if size(img, 3) == 3
        bg.imgGray = uint8(0.2989 * double(img(:,:,1)) + 0.5870 * double(img(:,:,2)) + 0.1140 * double(img(:,:,3)));
    else
        bg.imgGray = img;
    end
    bg.axisBox = double(info.axisBox(:))';
    bg.cropX0 = double(info.cx0);
    bg.cropY0 = double(info.cy0);
    bg.tempPng = tempPng;
    bg.hasBg = true;
    bg.pdfPath = pdfPath;
end

function deleteIfExistsSafe(fp)
    if ~isempty(fp) && isfile(fp)
        try, delete(fp); catch, end
    end
end
