
function CERVINO_computeCC(network, year, station1, location1, station2, location2, channel)
    addpath(genpath("lib"))

    % year comes in as a number (e.g. 2018)
    % year = string(year);

    % clear all
    close all
    clearvars -except network year station location channel  % don’t clear year
    
    year    = "2018";
    network = "1I";
    station1 = "MH36";
    station2 = "MH44";
    channel = "EHE.D";
    location1 = "A";
    location2 = "A";

    data_directory = "../data/" + network + "/" + station + "/" + year + "/" + channel;

    % List all .miniseed files in the directory
    filelist1 = dir(fullfile(data_directory, network + "." + station1 + "." + location1 + "." + channel + '*.mat'));
    filelist2 = dir(fullfile(data_directory, network + "." + station2 + "." + location2 + "." + channel + '*.mat'));
    TOT = length(filelist1);

    % fprintf('Processing year %s for network %s station %s location %s channel: %s\n', year, network, station, location, channel);
    % fprintf('Number of hourly files: %d\n\n', length(filelist));
    fprintf('Running CERVINO_computeCC for year %s for network %s station %s location %s channel: %s total files: %d\n', year, network, station, location, channel, TOT);

    savedir = "../results/crosscorrelation/" + network + "/"+ station1 + "/" + year + "/" + channel;
    if ~exist(savedir, 'dir')  % check if folder exists
        mkdir(savedir);         % create folder if it doesn't exist
    end
    
    % clear all
    % close all
    % clc

    comp   = 'E';                 %%%%%%%%%%%%% component: 'E', 'N', 'Z'
    % station1   = 'MH36';  station2 = 'MH44';
    filpat = '*';                 
    code1  = '1I6';   code2 = '1I4';   %%%%%%%% 
    savename = ['CCh_f2_20Hz_' comp];

    %Parameters
    std_range=4;  
    Fmin=2;
    Fmax=20;

    % for year=years
    % folder1=fullfile(root,station1,num2str(year),['EH' comp '.D']);
    % folder2=fullfile(root,station2,num2str(year),['EH' comp '.D']);
    % if ~exist(folder1,'dir') || ~exist(folder2,'dir')
    %     disp(['missing folder for year ' num2str(year)]); continue
    % end
    % FilList1=dir(fullfile(folder1,filpat));
    % FilList1=FilList1(~[FilList1.isdir]);
    TOT=size(filelist1,1);
    corr=[]; DV=NaN(1,TOT); FSall=NaN(1,TOT); 
    k=0;          

    for ite=1:TOT
        %S1
        filename1=filelist1(ite).name;
        %S2 (same hour, other station)
        filename2=filelist2(ite).name;
        if ~exist(fullfile(filename2),'file')
            continue
        end

        load(fullfile(folder1,filename1))   % must contain sig, FS, t (as before)
        % Extract variables (add semicolons to avoid console spam)
        sig = S.sig;
        t = S.t;
        FS = S.FS;

        SIG1=sig-mean(sig);
        FS1=FS;
        t1=t(1);
        
        load(fullfile(folder2,filename2))
        % Extract variables (add semicolons to avoid console spam)
        sig = S.sig;
        t = S.t;
        FS = S.FS;
        
        SIG2=sig-mean(sig);
        FS2=FS;

    
        if FS1~=FS2
            continue
        end
        FS=FS1;
        lapse_time=5*FS;

        duV_1=SIG1;
        duV_2=SIG2;

        %Whitening
        [duV_1_whitened] = blanch(duV_1,Fmin,Fmax,FS);
        [duV_2_whitened] = blanch(duV_2,Fmin,Fmax,FS);

        %Clipping, attenuation des signaux transitoires
        [duV_1_clipped] = func_clipping(duV_1_whitened,std_range);
        [duV_2_clipped] = func_clipping(duV_2_whitened,std_range);
        duV_1_clipped=duV_1_clipped(:);
        duV_2_clipped=duV_2_clipped(:);

        %Cross-correlation
        corr_hour=xcorr(duV_1_clipped,duV_2_clipped,lapse_time);

        k=k+1;
        if isempty(corr)                    
            corr=zeros(length(corr_hour),TOT);
        end
        corr(:,k)=corr_hour;
        DV(k)=t1;                         
        FSall(k)=FS;
        if mod(ite,500)==0, fprintf('%d: %d/%d\n',year,ite,TOT); end
    end

    corr=corr(:,1:k); DV=DV(1:k); FSall=FSall(1:k);
    save(fullfile(savedir,[savename '_' num2str(year)]),'corr','DV','FS','FSall','-v7.3')

    savename=[filename(1:24) + "_" + num2str(year) + ".mat"];
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    save(savedir + "/" + savename,'corr','DV','FS','FSall','-v7.3')            
    % end
