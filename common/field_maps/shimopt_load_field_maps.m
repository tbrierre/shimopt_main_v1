function field_maps = shimopt_load_field_maps(map_directory, subject_names)
%SHIMOPT_LOAD_FIELD_MAPS loads the field maps (.mat or .pfm files) of the map directory
%   field_maps = shimopt_load_field_maps(map_directory)                 all files
%   field_maps = shimopt_load_field_maps(map_directory, subject_names)  only these subjects
%                                                                     
%returns a cell array of field maps

    fprintf("LOADING FIELD MAPS...\n");
    if nargin > 1 && ~isempty(subject_names)
        files = string(strcat(subject_names, '.mat'));
    else
        files_struct = [dir(fullfile(map_directory, '*.mat')); dir(fullfile(map_directory, '*.pfm'))];
        files = string({files_struct.name});
    end

    %warn the user if we didn't find any files
    if(isempty(files)), warning("Found no field map files in %s", map_directory); end
    
    %load all the PFM files, and thrown them into the output cell
    field_maps = cell(length(files), 1);
    for i = 1:length(files)
        fprintf("\tLoading field map %d of %d...", i, length(files));
        
        %grab the file and load it via MATLAB file loader
        load_file = files(i);
        load_file = fullfile(map_directory, load_file);
        fm_data = load(load_file, '-mat', 'field_map_data');
        fm_data = fm_data.field_map_data;      
                     
        %save the file into the output cell
        field_maps{i} = fm_data;

        fprintf(" done.\n");
    end
    fprintf("...done\n");
end