function report = migrateLegacyDB(dryRun)
%MIGRATELEGACYDB Audit and migrate legacy pre-namespace AURAdb MAT files.
%
%   report = migrateLegacyDB()          % Dry run (audit only, default)
%   report = migrateLegacyDB(true)      % Dry run (audit only)
%   report = migrateLegacyDB(false)     % Back up & migrate legacy files to smps.*
%
%   This function temporarily adds BackCompat and removes RF Toolbox from
%   the MATLAB path (restored automatically via onCleanup) so legacy
%   capacitor/transistor/storedTopology objects can be loaded and re-saved
%   strictly under the smps.* namespace without permanently shadowing RF
%   Toolbox's capacitor class.
%
%   This function drafted by Gemini Neon (Medium), Dec 2026


    if nargin < 1
        dryRun = true;
    end

    rootDir = fullfile(userpath, 'SMPSToolbox', 'AURAdb');
    assert(isfolder(rootDir), 'AURAdb directory not found: %s', rootDir);

    thisFile = mfilename('fullpath');
    ssaDir = fileparts(fileparts(thisFile));
    backCompatDir = fullfile(ssaDir, 'BackCompat');

    % Save original path and configure safe temporary path
    origPath = path();
    cleanupObj = onCleanup(@() path(origPath));

    pathFolders = strsplit(origPath, pathsep);
    rfFolders = [pathFolders(contains(pathFolders, [filesep 'toolbox' filesep 'rf' filesep], 'IgnoreCase', true)), ...
                 pathFolders(contains(pathFolders, [filesep 'toolbox' filesep 'rfpcb' filesep], 'IgnoreCase', true))];
    if ~isempty(rfFolders)
        rmpath(rfFolders{:});
    end
    % Ensure BackCompat is NOT on path while inspecting raw saved class via whos()
    if isfolder(backCompatDir)
        if contains(path(), backCompatDir, 'IgnoreCase', true)
            rmpath(backCompatDir);
        end
    end

    legacyDirs = {'capacitorDB', 'transistorDB', 'storedTopologyDB'};
    report = struct('file', {}, 'savedClass', {}, 'action', {}, 'count', {}, 'message', {});

    if ~dryRun
        ts = datestr(now, 'yyyymmdd_HHMMSS'); %#ok<TNOW1,DATST>
        backupRoot = fullfile(rootDir, ['backup_' ts]);
        mkdir(backupRoot);
        fprintf('Backing up migrated files to: %s\n', backupRoot);
    end

    for d = 1:numel(legacyDirs)
        srcDir = fullfile(rootDir, legacyDirs{d});
        if ~isfolder(srcDir)
            continue;
        end
        mats = dir(fullfile(srcDir, '**', '*.mat'));
        for i = 1:numel(mats)
            fp = fullfile(mats(i).folder, mats(i).name);
            rel = strrep(fp, [rootDir filesep], '');

            entry = struct('file', rel, 'savedClass', '', 'action', 'skip', 'count', NaN, 'message', '');
            try
                s = whos('-file', fp);
                idx = find(strcmp({s.name}, 'obj'), 1);
                if isempty(idx)
                    entry.message = 'No variable named obj';
                    report(end+1) = entry; %#ok<AGROW>
                    continue;
                end
                entry.savedClass = s(idx).class;

                if startsWith(entry.savedClass, 'smps.')
                    entry.action = 'already_migrated';
                    report(end+1) = entry; %#ok<AGROW>
                    continue;
                end

                % Load legacy object with BackCompat shims temporarily enabled
                if isfolder(backCompatDir)
                    addpath(backCompatDir, '-begin');
                end
                loaded = load(fp, 'obj');
                if isfolder(backCompatDir)
                    rmpath(backCompatDir);
                end
                obj = loaded.obj;

                if isa(obj, 'smps.componentDB')
                    entry.count = length(obj);
                elseif isa(obj, 'smps.component') || isa(obj, 'smps.components.storedTopology')
                    entry.count = numel(obj);
                else
                    entry.action = 'unrecognized';
                    entry.message = sprintf('Loaded as unexpected class: %s', class(obj));
                    report(end+1) = entry; %#ok<AGROW>
                    continue;
                end

                % Map destination under smps.components.<legacyDir>
                destRel = fullfile(['smps.components.' legacyDirs{d}], ...
                    strrep(fp, [srcDir filesep], ''));
                destPath = fullfile(rootDir, destRel);

                if dryRun
                    entry.action = 'would_migrate';
                    entry.message = sprintf('Target: %s (%s -> %s)', destRel, entry.savedClass, class(obj));
                else
                    % Back up original
                    bkPath = fullfile(backupRoot, rel);
                    bkDir = fileparts(bkPath);
                    if ~isfolder(bkDir), mkdir(bkDir); end
                    copyfile(fp, bkPath);

                    % Save migrated object into namespaced folder (skip overwriting main DB file)
                    destDir = fileparts(destPath);
                    if ~isfolder(destDir), mkdir(destDir); end
                    if isfile(destPath)
                        entry.action = 'exists_skipped';
                        entry.message = sprintf('Destination already exists: %s', destRel);
                    else
                        save(destPath, 'obj', '-v7.3');
                        entry.action = 'migrated';
                        entry.message = sprintf('Saved clean %s to %s', class(obj), destRel);
                    end
                end
            catch e
                if isfolder(backCompatDir) && contains(path(), backCompatDir, 'IgnoreCase', true)
                    rmpath(backCompatDir);
                end
                entry.action = 'error';
                entry.message = sprintf('%s: %s', e.identifier, e.message);
            end
            report(end+1) = entry; %#ok<AGROW>
        end
    end

    % Print summary table
    if ~isempty(report)
        fprintf('\n=== AURAdb Legacy Migration Report (dryRun=%d) ===\n', dryRun);
        for i = 1:numel(report)
            fprintf('  [%s] %s (class=%s, count=%g) %s\n', ...
                report(i).action, report(i).file, report(i).savedClass, report(i).count, report(i).message);
        end
    else
        fprintf('No legacy AURAdb files found in %s\n', rootDir);
    end
end
