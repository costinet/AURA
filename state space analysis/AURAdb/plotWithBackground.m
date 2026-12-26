function ax = plotWithBackground(graph, varargin)
%PLOTWITHBACKGROUND Overlay digitized plot curves on a datasheet PDF or PNG.
%
%   ax = plotWithBackground(cpd, 'PdfPath', 'path/to/datasheet.pdf')
%   ax = plotWithBackground(cpd, 'ImagePath', pngPath, 'AxisBox', [L R B T], ...
%                           'AxisLimits', [xMin xMax yMin yMax], 'Parent', ax)
%
%   Supports lightweight dataSource metadata stored on componentPlotData
%   (pdfFile, page, plotBox in PDF points, axisLimits) so AURAdb never has
%   to embed or distribute PNG images. When 'PdfPath' is given, only that
%   plot region is rendered temporarily using PyMuPDF (via python).
%
%   This function drafted by Gemini Neon (Medium), Dec 2026

    p = inputParser;
    addParameter(p, 'PdfPath', '');
    addParameter(p, 'PdfDir', '');
    addParameter(p, 'ImagePath', '');
    addParameter(p, 'AxisBox', []);
    addParameter(p, 'AxisLimits', []);
    addParameter(p, 'BaseDir', '');
    addParameter(p, 'Dpi', 150);
    addParameter(p, 'PythonExe', '');
    addParameter(p, 'Parent', []);
    addParameter(p, 'LineWidth', 2.0);
    addParameter(p, 'Marker', '.');
    parse(p, varargin{:});
    opts = p.Results;

    ds = struct('type', 'unknown', 'pdfFile', '', 'sha256', '', ...
        'page', [], 'plotBox', [], 'figureId', '', 'extractionMethod', '');

    if isa(graph, 'smps.components.componentPlotData')
        titleStr = graph.title;
        axisType = graph.axisType;
        curves = graph.plotData;
        labels = graph.dataLabels;
        axisLimits = graph.axisLimits;
        if isprop(graph, 'dataSource') && isstruct(graph.dataSource)
            ds = graph.dataSource;
        end
        imgPath = '';
        axisBox = [];
    elseif isstruct(graph)
        titleStr = char(graph.title);
        if iscell(graph.axisType)
            axisType = graph.axisType;
        else
            axisType = cellstr(graph.axisType(:))';
        end
        cvList = graph.curves;
        if ~iscell(cvList), cvList = num2cell(cvList); end
        curves = cell(1, numel(cvList));
        labels = cell(1, numel(cvList));
        for i = 1:numel(cvList)
            labels{i} = char(cvList{i}.label);
            curves{i} = double(cvList{i}.data);
        end
        imgPath = '';
        if isfield(graph, 'imagePath'), imgPath = char(graph.imagePath); end
        axisBox = [];
        if isfield(graph, 'imageAxisBox'), axisBox = double(graph.imageAxisBox(:))'; end
        axisLimits = [];
        if isfield(graph, 'axisLimits'), axisLimits = double(graph.axisLimits(:))'; end
        if isfield(graph, 'dataSource') && isstruct(graph.dataSource)
            ds = graph.dataSource;
        end
    else
        error('plotWithBackground:InvalidInput', ...
            'First input must be a componentPlotData object or JSON graph struct.');
    end

    if ~isempty(opts.ImagePath), imgPath = char(opts.ImagePath); end
    if ~isempty(opts.AxisBox), axisBox = double(opts.AxisBox(:))'; end
    if ~isempty(opts.AxisLimits), axisLimits = double(opts.AxisLimits(:))'; end

    tempPng = '';
    cleanupObj = [];

    % On-demand PDF rendering using dataSource.{page, plotBox}
    pdfPath = char(opts.PdfPath);
    if isempty(imgPath) && isempty(pdfPath) && ~isempty(opts.PdfDir) && ~isempty(ds.pdfFile)
        cand = fullfile(char(opts.PdfDir), char(ds.pdfFile));
        if isfile(cand), pdfPath = cand; end
    end
    if isempty(imgPath) && ~isempty(pdfPath)
        assert(isfile(pdfPath), 'PDF not found: %s', pdfPath);
        assert(~isempty(ds.page) && numel(ds.plotBox) == 4, ...
            'Graph dataSource is missing page or plotBox [x0 y0 x1 y1] needed for PDF rendering.');

        pyExe = resolvePythonExe(char(opts.PythonExe));
        if isempty(pyExe)
            error('AURAdb:PythonNotFound', ...
                ['PDF background rendering requires Python 3 with PyMuPDF (pip install pymupdf). ' ...
                 'Configure via setpref(''AURAdb'',''PythonExe'',''/path/to/python''), ' ...
                 'pass ''PythonExe'', set env var AURA_PYTHON, or provide ''ImagePath'' instead.']);
        end

        tempPng = [tempname '.png'];
        tempPy = [tempname '.py'];
        cleanupObj = onCleanup(@() cleanupTemps({tempPng, tempPy}));
        b = double(ds.plotBox(:))';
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
            'print(json.dumps([(x0 - cx0) * s + 1, (x1 - cx0) * s + 1, (y1 - cy0) * s + 1, (y0 - cy0) * s + 1]))'
        };
        fid = fopen(tempPy, 'w', 'n', 'UTF-8');
        assert(fid > 0, 'AURAdb:PdfRenderFailed', 'Could not create temporary helper script: %s', tempPy);
        fprintf(fid, '%s\n', pyLines{:});
        fclose(fid);

        cmd = sprintf('"%s" "%s" "%s" %d %.4f %.4f %.4f %.4f 46 20 14 34 %d "%s"', ...
            pyExe, tempPy, pdfPath, round(ds.page) - 1, b(1), b(2), b(3), b(4), opts.Dpi, tempPng);
        [status, out] = system(cmd);
        if contains(out, 'AURA_PYMUPDF_MISSING')
            error('AURAdb:PyMuPDFNotInstalled', ...
                ['Python was found (%s), but PyMuPDF is not installed.\n' ...
                 'Install it with:\n  "%s" -m pip install pymupdf\n' ...
                 'or pass ''PythonExe'' / setpref(''AURAdb'',''PythonExe'',...) to an environment with PyMuPDF.'], ...
                pyExe, pyExe);
        elseif status ~= 0
            if ~isRunnablePython(pyExe)
                error('AURAdb:PythonNotFound', ...
                    ['Configured Python executable could not be run: "%s".\n' ...
                     'Install Python 3 + PyMuPDF (pip install pymupdf), update setpref(''AURAdb'',''PythonExe'',...), ' ...
                     'or provide ''ImagePath'' instead.'], pyExe);
            end
            error('AURAdb:PdfRenderFailed', 'PDF render failed:\n%s', strtrim(out));
        end
        linesOut = strtrim(splitlines(strtrim(out)));
        axisBox = jsondecode(linesOut{end})';
        imgPath = tempPng;
    end

    if ~isempty(imgPath) && ~isfile(imgPath) && ~isempty(opts.BaseDir)
        candidate = fullfile(opts.BaseDir, imgPath);
        if isfile(candidate), imgPath = candidate; end
    end

    assert(~isempty(imgPath) && isfile(imgPath), ...
        'Provide either ''PdfPath'' (matching dataSource.pdfFile="%s") or ''ImagePath''.', ds.pdfFile);
    assert(numel(axisBox) == 4, ...
        'AxisBox [colLeft colRight rowBottom rowTop] is required.');
    assert(numel(axisLimits) == 4, ...
        'AxisLimits [xMin xMax yMin yMax] is required.');

    if isempty(opts.Parent)
        figure('Name', ['QA Overlay: ' titleStr], 'Color', 'w');
        ax = axes();
    else
        ax = opts.Parent;
    end

    img = imread(imgPath);
    image(ax, img);
    axis(ax, 'image');
    set(ax, 'YDir', 'reverse');
    hold(ax, 'on');

    colL = axisBox(1); colR = axisBox(2);
    rowB = axisBox(3); rowT = axisBox(4);
    xMin = axisLimits(1); xMax = axisLimits(2);
    yMin = axisLimits(3); yMax = axisLimits(4);

    plot(ax, [colL colR colR colL colL], [rowB rowB rowT rowT rowB], ...
        '--', 'Color', [0 0.7 0], 'LineWidth', 1.2, 'HandleVisibility', 'off');

    colors = lines(max(numel(curves), 1));
    isLogX = strcmpi(axisType{1}, 'log');
    isLogY = strcmpi(axisType{2}, 'log');

    hLines = gobjects(1, numel(curves));
    for i = 1:numel(curves)
        xy = curves{i};
        if isempty(xy), continue; end
        x = xy(:, 1);
        y = xy(:, 2);

        if isLogX
            xn = (log10(x) - log10(xMin)) / (log10(xMax) - log10(xMin));
        else
            xn = (x - xMin) / (xMax - xMin);
        end
        if isLogY
            yn = (log10(y) - log10(yMin)) / (log10(yMax) - log10(yMin));
        else
            yn = (y - yMin) / (yMax - yMin);
        end

        px = colL + xn * (colR - colL);
        py = rowB - yn * (rowB - rowT);

        hLines(i) = plot(ax, px, py, '-', ...
            'Color', colors(i, :), ...
            'LineWidth', opts.LineWidth, ...
            'Marker', opts.Marker, ...
            'DisplayName', labels{i});
    end

    validH = hLines(isgraphics(hLines));
    if ~isempty(validH)
        legend(ax, validH, 'Location', 'best', 'Interpreter', 'none');
    end
    title(ax, titleStr, 'Interpreter', 'none');
    hold(ax, 'off');
    clear cleanupObj;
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

function cleanupTemps(files)
    for k = 1:numel(files)
        fp = files{k};
        if ~isempty(fp) && isfile(fp)
            try, delete(fp); catch, end
        end
    end
end
