
% This code is designed to plot the cortical intensities of the embryos
% with the X axis normalized for the length of the embryo. The aim of the
% code is to plot these profiles for the embryos once they are polarized
% and compare this profile between conditions (in my case C.elegans and
% P.pacificus). The code is taking the last frames of the polarizing phase
% (as defined in parameters file for the PIV code) and doing the mean through columns per each frame (result 1x X array). Then is doing the mean through frames 

% The code is working as follows:
% 1. Loop over conditions (Paths)
% 2. Loop over movies and substract the A0 mask from PIVlab_res.mat file & the parameters.
% 3. Runs function Int_bins_each_t_v1 where the result is the binned mean.
%   3.1. Rotates the mask and get dimensions
%   3.2. Extract whole frame intensity values per pixel (usually on Nikon SD is 1024x1024 when this ROI is adjusted.
%   3.3. Multiply the image (frame) per the mask so it gives NaN values to those pixels outside the mask.
%   3.4. It does bilinear interpolation to rotate the imaged already filtered by the mask.
%   3.5. Extract the central region of the embryo (half_stripewidth) and normalized the values with respect to the dimensions of the mask.
%   3.6. Then it bines the values of these selected region to distribute them on 18 bins (No_bins).
%   3.7. It compute the mean (and/or median) of the columns giving as a result 1 x 18 double array per each loop.
%   3.8. It concatenates all the frames measured in a 11 x 18 double array (11 when you set 10 on variable no_int_frames) and store results as (resw_tmp), this is the result per timepoint (frame) in each raw and total numbers of raws is the total number of frames analyzed.
% 4. It does the mean over the means (mean per column in each 11 x 18 double array) - there is one per embryo.
% 5. It plots the mean per embryo (faint lines) and the mean over embryos (dark line) with the SEM shadded.
%                                                   07/11/2025 - Mario



clear all; close all;

%% Paths and labels

Path{1} = 'C:\Users\Mario\Desktop\TCM012\PIV\Agar 2%\';
Path{2} = 'C:\Users\Mario\Desktop\TCM012\PIV\25 Channels\';
Path{3} = 'C:\Users\Mario\Desktop\SA1905_Nikon_AR_PIV_v2\SA1905_25Ch_Agar_preprocessing\PIV\Agar 2%\';
Path{4} = 'C:\Users\Mario\Desktop\SA1905_Nikon_AR_PIV_v2\SA1905_25Ch_Agar_preprocessing\PIV\25 Channels\';

Caseleg = {'TCM012 Agar', 'TCM012 25Ch','SA1905 Agar', 'SA1905 25CH'};

%% Parameters they are the same as the PIV_v10 code

No_bins = 18;
half_stripewidth = 60;
no_int_frames = 10;

bins = 1:No_bins;
bins_norm = linspace(0, 1, No_bins); % normalized x-axis, is giving the values from 0 to 1 corresponding to the No_bins already defined.

figure; hold on; % one figure for all conditions

colors = lines(length(Path)); % assign colors for each condition

%% Loop over conditions
for h = 1:length(Path)
    
    cd(Path{h});
    Movie_folders = dir;
    % Filter only directories (exclude '.' and '..')
    Movie_foldername = {Movie_folders([Movie_folders.isdir] & ~ismember({Movie_folders.name},{'.','..'})).name};
    data_sorted = natsortfiles(Movie_foldername); % it sorts the files in a natural way (0,1,2...) instead of (1, 10, 2,...).
    Num_Movies = length(Movie_foldername); % gets the total number of movies (embryos)

    % Pre-allocate the array to store the means poer movie
    all_movies_mean = NaN(Num_Movies, No_bins);
    
    %% Loop over movies and find the mask per embryo
    for Movie = 1:Num_Movies
        cd(fullfile(data_sorted{Movie}, 'PIV_analysis\Results_PIVlab'));
        load('PIVlab_res.mat');
        mask = PIVlab_res.mask;
        cd ../../;
        
        % Read parameters
        degree = textread('parameters.txt','%*s %d',1);
        first  = textread('parameters.txt','%*s %*d %*s %d',1);
        last   = textread('parameters.txt','%*s %*d %*s %*d %d',1);
        background = textread('parameters.txt','%*s %*d %*s %*d %*d %*s %d');
        specifyframes = last-no_int_frames:last; % dwfines the number of frames where the calculations will be done. For the polarization profile I am taking the last frames of the polarizing phase as defined in parameters. It takes the number of frames to be analyzed (no_int_frames - Eg. for a value of 10 it takes 11 frames))

        % Choose the TIFF file. Here we have in the same folder the movie and the A0 mask, next steps process both
        dirOutput = dir('*.tif'); % structural array
        fileNames = {dirOutput.name}; % 1 x X cell array
        [~, indx_max] = max([length(imfinfo(fileNames{1})), length(imfinfo(fileNames{2}))]); % 1x1 double array with total number of files taht are 2.
        filename = fileNames{indx_max}; % here is definning the filename taking the last name of the list. The A0 file is the first of the list and the full film the last one.

        % Extract binned intensities for this movie
        res_tmp = Int_bins_polarized(No_bins, bins, degree, filename, specifyframes, half_stripewidth, mask);
        res_tmp = res_tmp - background;
        
        % Mean across timepoints (frames) per movie
        all_movies_mean(Movie, :) = mean(res_tmp, 1, 'omitnan');
        
        % Plot individual movie trace (faint lines, not in legend)
        plot(bins_norm, all_movies_mean(Movie,:), '-', 'Color', [colors(h,:) 0.3], 'HandleVisibility','off');
        cd ..;
    end
    
    % Mean and SEM across movies
    mean_all = mean(all_movies_mean, 1, 'omitnan');
    sem_all = std(all_movies_mean, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(all_movies_mean), 1));
    
    % Plot shaded SEM
    fill([bins_norm, fliplr(bins_norm)], ...
         [mean_all+sem_all, fliplr(mean_all-sem_all)], ...
         colors(h,:), 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility','off');
    
    % Plot mean line on top
    plot(bins_norm, mean_all, 'o-', 'LineWidth', 1.5, 'Color', colors(h,:), 'DisplayName', Caseleg{h});
    
    % % Plot individual movie dots on top of the mean
    % for Movie = 1:Num_Movies
    %     scatter(bins_norm, all_movies_mean(Movie,:), 50, colors(h,:), 'filled', 'MarkerFaceAlpha', 0.6, 'HandleVisibility','off');
    % end
end

xlabel('Normalized bin position');
ylabel('Mean intensity ± SEM');
title('Mean intensity across embryos');
grid on; 
legend('Location','best');
