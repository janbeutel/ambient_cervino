function CERVINO_computeAC(network, year, station, location, channel)
    addpath(genpath("lib"))

    % year comes in as a number (e.g. 2018)
    % year = string(year);

    % clear all
    close all
    clearvars -except network year station location channel  % don’t clear year
    
    year    = "2018";
    network = "1I";
    station = "MH44";
    channel = "EHE.D";
    location = "A";

    data_directory = "../data/" + network + "/" + station + "/" + year + "/" + channel;

    % List all .miniseed files in the directory
    filelist = dir(fullfile(data_directory, network + "." + station + "." + location + "." + channel + '*.mat'));
    TOT = length(filelist);

    % fprintf('Processing year %s for network %s station %s location %s channel: %s\n', year, network, station, location, channel);
    % fprintf('Number of hourly files: %d\n\n', length(filelist));
    fprintf('Running CERVINO_computeAC for year %s for network %s station %s location %s channel: %s total files: %d\n', year, network, station, location, channel, TOT);

    savedir = "../results/autocorelation/" + network + "/"+ station + "/" + year + "/" + channel;
    if ~exist(savedir, 'dir')  % check if folder exists
        mkdir(savedir);         % create folder if it doesn't exist
    end

    comp   = 'E';                 %%%%%%%%%%%%% component: 'E', 'N', 'Z'
    filpat = '*';                 %%%%%%%%%%%%%
    savename = ['ACh_f2_20Hz_' comp];
    std_range=4;  %clipping threshold
    Fmin=2;
    Fmax=20;

    TOT=size(filelist,1)
    corr=[]; DV=NaN(1,TOT); FSall=NaN(1,TOT);  
    k=0;        

    for ite=1:size(filelist,1)
        % Get file info
        folder = filelist(ite).folder;
        filename = filelist(ite).name;
        fprintf("Processing %s/%s \n", folder, filename);

        % Build full path and load safely
        fullpath = fullfile(folder, filename);
        S = load(fullpath);

        % Extract variables (add semicolons to avoid console spam)
        sig = S.sig;
        t = S.t;
        FS = S.FS;
        
        SIG1=sig-mean(sig);
        lapse_time=5*FS;
        
        duV_1=SIG1;
        
        %Whitening
        [duV_1_whitened] = blanch(duV_1,Fmin,Fmax,FS);
        
        %Clipping, attenuation des signaux transitoires
        [duV_1_clipped] = func_clipping(duV_1_whitened,std_range);
        duV_1_clipped=duV_1_clipped(:);
        
        %Autocorrelation (= xcorr of the signal with itself)
        corr_hour=xcorr(duV_1_clipped,duV_1_clipped,lapse_time);
        
        k=k+1;
        if isempty(corr)                    % preallocate once per year
            corr=zeros(length(corr_hour),TOT);
        end
        corr(:,k)=corr_hour;
        DV(k)=t(1);
        FSall(k)=FS;
        % if mod(ite,500)==0, fprintf('%d: %d/%d\n',year,ite,TOT); end
        if mod(ite,500)==0, fprintf('%s: %d/%d\n',string(year),ite,TOT); end
    end

    corr=corr(:,1:k); DV=DV(1:k); FSall=FSall(1:k);
    % save(fullfile(savedir,[savename '_' num2str(year)]),'corr','DV','FS','FSall','-v7.3')

    savename=[filename(1:24) + "_" + num2str(year) + ".mat"];
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    save(savedir + "/" + savename,'corr','DV','FS','FSall','-v7.3')            
    % end
