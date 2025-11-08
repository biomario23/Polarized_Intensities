function res = Int_bins_polarized(No_bins,bins, degree,filename,specifyframes, half_stripewidth,mask)
% This function originally is coming from Int_middle_bins_each_t_v10 that
% is the function that runs inside the code Plot_bar_cortex_intensity_v10
% that is called on EarlyFlows_v10.

% I modified it so nit's doing the intensity calculations along the whole
% length of the mask.


% preallocate Intensity_bins:
Intensity_bins = nan(size(bins));

%% load and rotate mask & get dimensions
rot_mask = imrotate(mask,degree);
rot_mask(rot_mask == 0) = nan;
[m n] = find(rot_mask == 1);

% Find parameters based on the mask dimensions
Ppole = max(max(n)); % posterior pole column number
Apole = min(min(n)); % anterior pole column number
ELength = Ppole - Apole; % embryo length
h_top = min(min(m)); % top pixel
h_bottom = max(max(m)); % bottom pixel NOTE: in an image the upper side has low row number, matrix convention.
ecenter_y = (h_bottom - h_top)/2;
ecenter_y = ecenter_y+ h_top;
binwidth = ELength/No_bins; % define binwidth by normalizing the AP axis
No_binseq = round(Apole:binwidth:Ppole);  % round the coordinates along the AP axis


%% Load + rotate image seq
frame_inc = 1;
for  p = specifyframes
    im(:,:,frame_inc) = double(imread(filename,specifyframes(frame_inc)));
    im_mask(:,:,frame_inc) = double(imread(filename,specifyframes(frame_inc))) .*mask ;
    frame_inc = frame_inc+1;
end
% NOTE!!!: Changed the interpolation method in the next line
im_rot = imrotate(im_mask,degree,'bilinear'); % interpolate bilinear here, changed this (15 feb 18) interpolation method should not make a big difference for the final outcome though



%% extract intensities in bins from timepoint to timepoint

    for time = 1 : length(im(1,1,:));
    
        % Extract the region of the image covered by the mask and call it 'a'
        % The first term approximates the total width of the embryo in pixels
        % (on my Agar SA1905 no01, 121), the second term rounds the length of
        % the embryo from Apole to Ppole. (on my eg. 463)
        a = im_rot( round(ecenter_y - half_stripewidth) : round(ecenter_y + half_stripewidth) , No_binseq(bins(1)):No_binseq(bins(end)+1)-1,time);
    
        Bin_Xaxis = NaN(1,No_bins); % preallocate no of bins
    
        for bin = 1 : No_bins
    
            [nRows, nCols] = size(a);
            
            % Preallocate
            a_binned = nan(nRows, No_bins);
            
            % Define bin edges over columns
            edges = round(linspace(1, nCols+1, No_bins+1));
            
                for b = 1:No_bins
                    cols_in_bin = edges(b):(edges(b+1)-1); % number of columns used for the mean in this bin
                    a_binned(:, b) = mean(a(:, cols_in_bin), 2, 'omitnan'); % mean across selected columns, so it's the mean per bin. The variable is preallocated with NaN matrix. In each round of the looop it fills one column.
                end
                
            Intensity_bins (time,:) = nanmean(a_binned,1); % to compute the mean ignoring NaN values per each column (a,1), per each row (a,2).


        end
    end

    res = Intensity_bins;

end

