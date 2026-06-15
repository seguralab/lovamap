function setup_lovamap()
    % LOVAMAP setup script

    fprintf('--- LOVAMAP SETUP STARTING ---\n');

    %% 1. Check and install required MathWorks toolboxes
    requiredToolboxes = {
        'Image Processing Toolbox'
        'Statistics and Machine Learning Toolbox'
    };

    v = ver;
    installedToolboxes = {v.Name};

    missing = {};
    for i = 1:length(requiredToolboxes)
        if ismember(requiredToolboxes{i}, installedToolboxes)
            fprintf('✔ %s already installed.\n', requiredToolboxes{i});
        else
            fprintf('✘ Missing: %s\n', requiredToolboxes{i});
            missing{end+1} = requiredToolboxes{i}; %#ok<AGROW>
        end
    end

    if ~isempty(missing)
        fprintf(['\nOne or more required MathWorks toolboxes are missing.\n' ...
                 'MATLAB does not allow these to be installed from a script.\n' ...
                 'Install them via:  Home tab > Add-Ons > Get Add-Ons  (search by name)\n' ...
                 'Then re-run setup_lovamap.\n']);
        return;
    end

    %% 2. Install third-party dependencies (if not already on path)

    externalDir = fullfile(pwd, 'external');
    if ~exist(externalDir, 'dir')
        mkdir(externalDir);
        fprintf('Created missing external/ folder. Please add dependencies.\n');
    end

    download_third_party_dependencies(externalDir);

    thirdPartyFolders = {
        'external/SLM'
        'external/circlefit3d'
        'external/inhull'
        'external/distinct_colors'
        'external/GetFullPath'
    };

    for i = 1:length(thirdPartyFolders)
        folderPath = fullfile(pwd, thirdPartyFolders{i});
        if exist(folderPath, 'dir')
            addpath(genpath(folderPath));
            fprintf('✔ Added to path: %s\n', folderPath);
        else
            warning('Dependency folder not found: %s', folderPath);
        end
    end

    %% 3. Compile MEX files
    fprintf('\n--- Checking C++ Compiler Configuration ---\n');

    if ismac
        platformNote = ' (macOS detected)';
    elseif ispc
        platformNote = ' (Windows detected)';
    elseif isunix
        platformNote = ' (Linux detected)';
    else
        platformNote = ' (Unknown OS)';
    end
    
    fprintf('Operating System: %s%s\n', computer, platformNote);

    cfg = mex.getCompilerConfigurations('C++', 'Selected');
    if isempty(cfg)
        warning('No supported C++ compiler configured.');
    
        if ismac
            cltClang = '/Library/Developer/CommandLineTools/usr/bin/clang++';
            xcodeApp = '/Applications/Xcode.app';
            if exist(cltClang, 'file') && ~exist(xcodeApp, 'dir')
                fprintf(['Detected Xcode Command Line Tools but no full Xcode install.\n' ...
                         'MATLAB''s mex setup checks for an accepted Xcode license and fails\n' ...
                         'when only the Command Line Tools are present. To work around this,\n' ...
                         'run the following in a terminal to mark the license as accepted:\n\n' ...
                         '   defaults write com.apple.dt.Xcode IDEXcodeVersionForAgreedToGMLicense 14.0\n' ...
                         '   defaults write com.apple.dt.Xcode IDEXcodeVersionForAgreedToGMLicense_v3 14.0\n\n' ...
                         'Then in MATLAB:  mex -setup C++\n\n']);
            else
                fprintf(['On macOS, MATLAB needs either the full Xcode install or the Xcode\n' ...
                         'Command Line Tools to compile MEX files.\n' ...
                         '   Steps:\n' ...
                         '   1. Install Xcode from the App Store, OR run:  xcode-select --install\n' ...
                         '   2. If using full Xcode, run:  sudo xcodebuild -license accept\n' ...
                         '   3. In MATLAB:  mex -setup C++\n\n']);
            end
        elseif ispc
            fprintf(['On Windows, you can install the MinGW-w64 compiler using MATLAB Add-On Explorer.\n' ...
                     '   Then run in MATLAB:  mex -setup C++\n\n']);
        elseif isunix
            fprintf('On Linux, install GCC/G++ and run:  mex -setup C++\n');
        else
            fprintf('Unknown OS — please consult MATLAB compiler setup docs.\n');
        end
    
        fprintf('Then re-run setup_lovamap to compile MEX files.\n');
        return;
    else
        fprintf('✔ Using C++ compiler: %s\n', cfg.Name);
    end
    
    try
        fprintf('Compiling MEX files...\n');
        mexDir = fullfile(pwd, 'mex-lovamap');
        oldDir = pwd;
        restoreDir = onCleanup(@() cd(oldDir));
        cd(mexDir);
        compile_mex;
        clear restoreDir;
        fprintf('✔ MEX files compiled successfully.\n');
    catch ME
        warning(ME.id, '%s', ME.message);
    end

    mexDir = fullfile(pwd, 'mex-lovamap');
    if exist(mexDir, 'dir')
        addpath(genpath(mexDir));
        fprintf('✔ Added source code to path: %s\n', mexDir);
    else
        warning('mex-lovamap/ folder not found. LOVAMAP may not run correctly.');
    end


    %% 4. Add /src to path
    srcDir = fullfile(pwd, 'src');
    if exist(srcDir, 'dir')
        addpath(genpath(srcDir));
        fprintf('✔ Added source code to path: %s\n', srcDir);
    else
        warning('src/ folder not found. LOVAMAP may not run correctly.');
    end


    %% 5. Done
    fprintf('--- LOVAMAP SETUP COMPLETE ---\n');
end

function download_third_party_dependencies(externalDir)
    dependencies = {
        'SLM', 'https://www.mathworks.com/matlabcentral/mlc-downloads/downloads/submissions/24443/versions/15/download/zip'
        'circlefit3d', 'https://www.mathworks.com/matlabcentral/mlc-downloads/downloads/submissions/34792/versions/2/download/zip';
        'inhull', 'https://www.mathworks.com/matlabcentral/mlc-downloads/downloads/submissions/10226/versions/3/download/zip';
        'distinct_colors', 'https://www.mathworks.com/matlabcentral/mlc-downloads/downloads/submissions/29702/versions/3/download/zip';
        'GetFullPath', 'https://www.mathworks.com/matlabcentral/mlc-downloads/downloads/e5728cef-4a80-11e4-9553-005056977bd0/8a238c41-22be-43c2-833b-9818e66489f1/packages/zip';
    };

    for i = 1:size(dependencies, 1)
        name = dependencies{i,1};
        url = dependencies{i,2};
        targetFolder = fullfile(externalDir, name);
        if ~exist(targetFolder, 'dir')
            fprintf('⬇ Downloading and extracting %s...\n', name);
            zipFile = fullfile(externalDir, [name '.zip']);
            try
                websave(zipFile, url);
                unzip(zipFile, targetFolder);
                
                % Normalize folder contents
                contents = dir(targetFolder);
                subdirs = contents([contents.isdir] & ~startsWith({contents.name}, '.'));
                if numel(subdirs) == 1
                    nested = fullfile(targetFolder, subdirs(1).name);
                    movefile(fullfile(nested, '*'), targetFolder);
                    rmdir(nested, 's');
                end

                delete(zipFile);
                fprintf('✔ %s installed in %s\n', name, targetFolder);
            catch ME
                warning('Failed to download %s: %s', name, ME.message);
            end
        else
            fprintf('✔ %s already exists. Skipping download.\n', name);
        end
    end
end