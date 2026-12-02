%
function generateTiffStack_3D_over_time(CBV_SP_fboi)
    %%
    svpath = uigetdir('D:\', 'Select the save path');
    svpath = [svpath, '\'];
    
    
    %% Define the color limits
    cmap = turbo;
    cr = [prctile(CBV_SP_fboi, 1, "all"), prctile(CBV_SP_fboi, 97, "all")]
    
    % Generate new scale (from https://www.mathworks.com/matlabcentral/answers/613976-volshow-contrast-or-scaling-the-colormap)
    newscale = linspace(min(CBV_SP_fboi(:)) - min(cr(:)),...
        max(CBV_SP_fboi(:)) - min(cr(:)), size(cmap, 1))/diff(cr);
    newscale(newscale < 0) = 0;
    newscale(newscale > 1) = 1;
    
    % Alphamap
    shift_factor1 = 0.01;
    ramp_to_uniform_alphamap = ones(size(cmap, 1), 1);
    temp = 1:shift_factor1*length(ramp_to_uniform_alphamap);
    ramp_to_uniform_alphamap(temp) = (temp - 1).*(1./length(temp));
    grid_alphamap = linspace(0, 1, size(cmap, 1))';
    ramp_alphamap = grid_alphamap - max(grid_alphamap) .* shift_factor1;
    ramp_alphamap(ramp_alphamap < 0) = 0;
    
    %% Plot
    nf = size(CBV_SP_fboi, 4); % # frames
    
    % Set up a tiff stack
    stack = Tiff([svpath, '3D_stack.tif'], 'w');
    %     xz_tagstruct.ImageLength = nzp;
    %     xz_tagstruct.ImageWidth = nxp;
    tagstruct.Photometric = Tiff.Photometric.RGB;
    tagstruct.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
    tagstruct.BitsPerSample = 8;
    tagstruct.SamplesPerPixel = 3;
    tagstruct.Software = 'MATLAB';
    tagstruct.Compression = Tiff.Compression.Deflate;
    setTag(stack, tagstruct) % set the tags
    
    viewer = viewer3d(BackgroundColor = "white", ...
        BackgroundGradient="off", ...
        RenderingQuality = "high", ...
        Denoising = "on", ...
        SpatialUnits = "pixels", ...
        Box = "off");
    
    % Do frame 1 first
    v = volshow(CBV_SP_fboi(:, :, :, 1), 'Colormap', cmap, ...
        Parent = viewer, ...
        RenderingStyle = "GradientOpacity", ... % "MaximumIntensityProjection" "VolumeRendering" 
        SpecularReflectance = 1, ...
        Alphamap = ramp_to_uniform_alphamap); % "linear" ones(size(cmap, 1), 1)  ramp_alphamap
    v.Colormap = interp1(linspace(0, 1, size(cmap, 1)), cmap, newscale);
    
    warning('Need to make it so that you pause here to readjust the view angle')
    frame = getframe;
    rgb = frame2im(frame);      % convert the frame to rgb data
    tagstruct.ImageLength = size(rgb, 1);
    tagstruct.ImageWidth = size(rgb, 2);
    setTag(stack, tagstruct) % set the tags
    write(stack, rgb)
    
    % Go through the rest of the frames
    for fi = 2:nf
    % for fi = 2:4
        v.Data = CBV_SP_fboi(:, :, :, fi); % Update the volume
        frame = getframe;
        rgb = frame2im(frame);      % convert the frame to rgb data
    
        writeDirectory(stack)
        setTag(stack, tagstruct)
        write(stack, rgb)
    end
    close(stack)

end