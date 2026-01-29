function CERVINO_azimuth(network, year, station, location, channel)
    addpath(genpath('lib'));

    % year comes in as a number (e.g. 2018)
    year = string(year);

    close all
    clearvars -except network year station location channel  % don’t clear year

    data_directory = "../data/" + network + "/" + station + "/" + year + "/" + channel;
    % List all .miniseed files in the directory
    filelist = dir(fullfile(data_directory, network + "." + station + "." + location + "." + channel + '*.mat'));
    TOT = size(filelist,1)

    savedir = "../results/azimuth/" + network + "/"+ station + "/" + year
    if ~exist(savedir, 'dir')  % check if folder exists
        mkdir(savedir);         % create folder if it doesn't exist
    end

    fprintf("Running CERVINO_azimuth for year %s, station %s, location %s, channel %s, %d\n", year, station, location, channel, TOT)

    %Nom du programme: func_azimut.m
    %Description:
    %P. Bottelin, mai 2012

    % Initialisation
    % clear all;
    % close all;
    % clc;

    %Parametres

    Plan='azimut';

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Import Data %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % TOT = size(FilListE,1);
    %PSD_all=zeros(16385,TOT);
    DVec=zeros(TOT,6);

    FS=250; %Hz

    for ite= 1:1:TOT
        fprintf("Event %d, station %s, channel %s, %s\n", ite, station, channel, filelist(ite).name)

        % get the file name:
        folder = filelist(ite).folder;
        filename = filelist(ite).name;
        filepath = fullfile(folder, filename); % safer than string concatenation

        try
            load(filepath); % load into a struct
            sigE=sig;
            LE=length(sigE);
        catch ME
            warning('Failed to load %s: %s', filepath, ME.message);
            continue; % skip this file
        end

        try
            filepath = strrep(filepath, 'EHE', 'EHN');
            load(filepath); % load into a struct
            sigN=sig;
            LN=length(sigN);
        catch ME
            warning('Failed to load %s: %s', filepath, ME.message);
            continue; % skip this file
        end

        try
            filepath = strrep(filepath, 'EHN', 'EHZ');
            load(filepath); % load into a struct
            sigZ=sig;
            LZ=length(sigZ);
        catch ME
            warning('Failed to load %s: %s', filepath, ME.message);
            continue; % skip this file
        end

        fs_test=250; %sampling frequency (Hz)
        % lg_fenetre_temps=50; %Lg win noise processed (s)
        lg_fenetre_temps=300; %Lg win noise processed (s) 5 min
        apodisation=0.1; %0.1
        nfft=4096/2;%
        % nfft=2^nextpow2(lg_fenetre_temps*fs_test); 
        Daz=1; %Pas azimutal (�)
        r=1; %decimation factor %4
        fs_decim=fs_test/r; %sampling frequency after decimation
        std_range=4;

        switch Plan
            case 'azimut'
                Comp_1='N';
                Comp_2='E';
            case 'dip_E'
                Comp_1='Z';
                Comp_2='E';
            case 'dip_N'
                Comp_1='Z';
                Comp_2='N';
        end

        V=sigZ;
        N=sigN;
        E=sigE;

        Vm=mean(V);
        Nm=mean(N);
        Em=mean(E);

        V=V-Vm;
        N=N-Nm;
        E=E-Em;

        % Band pass filter 
        % [b,a] = butter(4, [8 40]/(FS/2), 'bandpass');
        % [b,a] = butter(4, [8 55]/(FS/2), 'bandpass');

        % N = filtfilt(b,a,N);
        % E = filtfilt(b,a,E);
        % V = filtfilt(b,a,V);

        trace_v=[V N E];

        year=str2num(filename(17:20));
        month=str2num(filename(21:22));
        day=str2num(filename(23:24));
        hour=str2num(filename(26:27));
                
        DVec(ite,1:4)=[year month day hour];
        DVec(ite,5:6)=0;
        
        x=linspace(datenum(DVec(ite,:)),datenum(DVec(ite,:))+(1/24),3600*FS);
            
        %%%%%%%%%%%%%%%%%%Debut main%%%%%%%%%%%%%%%%%%%%
        Daz=Daz*pi/180; %en rad
        theta=0:Daz:pi;

        vect_fz=(fs_decim/2)*linspace(0,1,nfft/2+1); %construction du vecteur frequence

        %NORD
        tV_H=x;
        dV_H=trace_v(:,2);
        fs_H=250;
    
        %Clipping
        [dV_H]= func_clipping(dV_H,std_range);
        
        %FFT
        [f_H,S_H]=func_spectre_puissance_c(dV_H,fs_H,nfft,apodisation);
                
        %EST
        tV_L=x;
        dV_L=trace_v(:,3);
        fs_L=250;
        
        %Clipping
        [dV_L]= func_clipping(dV_L,std_range);
        
        %FFT
        [f_L,S_L]=func_spectre_puissance_c(dV_L,fs_L,nfft,apodisation);
        
        %%%%Initialization
        Somme_azimuth=zeros(length(theta),length(S_H));
        nb_azimuth=0;
                
        %         figure
        %         plot(tV_H,dV_H,'-b');
        %         hold on;
        %         plot(tV_L,dV_L,'-r');
        %         
        %         figure
        %         plot(f_H,S_H,'-b');
        %         hold on;
        %         plot(f_L,S_L,'-r');
                
        %Tests
        if fs_H~=fs_L
            disp('fs mismatch - no processing');
        else
            
            fs=fs_H;
            clear fs_H fs_L
            if (length(dV_H)>lg_fenetre_temps*fs)&&(length(dV_L)>lg_fenetre_temps*fs)
                for w=1:(floor(length(dV_H)/(lg_fenetre_temps*fs)))-1
                    
                    signal_fenetre_H=dV_H((w-1)*lg_fenetre_temps*fs+w:w*lg_fenetre_temps*fs+w);
                    signal_fenetre_L=dV_L((w-1)*lg_fenetre_temps*fs+w:w*lg_fenetre_temps*fs+w);
                    
                    [Vect_f_H,S_c_H]=func_spectre_puissance_Cnov(signal_fenetre_H,fs,nfft,apodisation);
                    [Vect_f_L,S_c_L]=func_spectre_puissance_Cnov(signal_fenetre_L,fs,nfft,apodisation);
                    
                    %Test
                    if Vect_f_H==Vect_f_L
                        Vect_f=Vect_f_H;
                        clear Vect_f_H Vect_f_L
                        %Rotation des spectres complexes
                        for i_theta=1:length(theta)
                            S_tournant=zeros;
                        end
                        for i_theta=1:length(theta)
                            for i_f=1:length(Vect_f)
                                S_tournant(i_theta,i_f)=(S_c_H(i_f).*cos(theta(i_theta)))+(S_c_L(i_f).*sin(theta(i_theta)));
                            end
                        end
                        S_puissance_tournant=abs(S_tournant);
                        Somme_azimuth=Somme_azimuth+S_puissance_tournant;
                        nb_azimuth=nb_azimuth+1;
                        clear S_puissance_tournant S_tournant
                    else
                        disp('Vect_f mismatch - no processing');
                    end
                end
                
            end
        end
        
                
        %     disp([Site ' ' Capteur_traite ' ' Jour '   done']);
        %     
            
        %     if Somme_azimuth~=zeros(1,1);
        %%Save
        Somme_azimuth=Somme_azimuth./nb_azimuth;
        Somme_azimuth_range=Somme_azimuth(:,:);
        Vect_f_range=Vect_f(1,:);

        fmin=9;
        % fmax=35;
        fmax=50;
        fmax_limit= fmax;
        Daz=1; %pas azimutal en degr�s
        Daz=Daz*pi/180; %en rad
        % 
        % %Display parameters
        N=1; % fattore di zoom per la dimensione del round 
        n2=(fmax-fmin)/(fmin); %facteur pour faire varier l'interieur des ronds.
        %Pour commencer a zero au centre, on doit avoir n2=(fmax-fmin)/(fmin)
        freq_ref=[5 10]; % frequences pour la 'grille' circulaire (ne pas indiquer le zero)


        %Recherche auto des frequences et des angles representes
        indf=find(fmin<= Vect_f(:) & Vect_f(:)<=fmax);
        f=Vect_f(indf);
        theta=0:Daz:pi;
        Super_azimuth=Somme_azimuth;
        Super_azimuth=Super_azimuth(:,indf);
        % Super_azimuth=sqrt(Super_azimuth);

        [A B]=find(Super_azimuth(:,:)==max(max(Super_azimuth(:,:))));
        tmax=theta(A(1,1));
        fmax=f(B(1,1));
        sta=1;
        massimi(ite,:)=[fmax rad2deg(tmax)];                  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        % %%%%%%%%%%%%%%%AFFICHAGE
        % %Lissage du diagramme-----------------------------------------------------
        % for FQ=1:size(Super_azimuth,1)
        %     Super_azimuth(FQ,:)=smooth(Super_azimuth(FQ,:),5,'moving');
        % % %     Super_azimuth(FQ,:)=smooth(Super_azimuth(FQ,:),21,'sgolay',3);
        % end
        % clear FQ

        % %passage des coordonnees polaires aux coordonnees cartesiennes-------------
        % for i_theta=1:length(theta)
        %     for i_f=1:length(f)
        %         xx(i_f,i_theta)=((f(i_f))-(fmin)+((fmax-fmin)/n2))*sin((theta(i_theta)-Daz/2));%*pi/180);
        %         yy(i_f,i_theta)=((f(i_f))-(fmin)+((fmax-fmin)/n2))*cos((theta(i_theta)-Daz/2));%*pi/180);
        %     end
        % end
        % xx=xx';
        % yy=yy';

        % %Representation graphique--------------------------------------------------

        % %title(sta,'FontSize',14,'FontWeight','bold','color',[.2 .2 .2])
        % hold on
        % Super_azimuth=Super_azimuth.^2; %energie

        % %Trace
        % %     surf(N*xx,N*yy,10*log10(Super_azimuth),'LineStyle','none')
        % %     hold on
        % %     surf(-N*xx,-N*yy,10*log10(Super_azimuth),'LineStyle','None')
        % %     hold on
        % surf(N*xx,N*yy,(Super_azimuth),'LineStyle','none')
        % hold on
        % surf(-N*xx,-N*yy,(Super_azimuth),'LineStyle','None')
        % hold on

        % % %Reperes
        % % for fff=1:length(freq_ref)
        % %     hold on
        % %     plot_circle(0,0,1,N*((freq_ref(fff))-(fmin)+((fmax-fmin)/n2)),'-k')
        % % end
        % % hold on
        % % plot_circle(0,0,1,N*0.01,'-k') %trace du zero au centre
        % % set(gcf,'Visible','on')

        % %Ajuste la vue
        % view(0,90)
        % axis equal
        % set(gca,'Visible','off')
        % set(findall(gca, 'type', 'text'), 'visible', 'on')
        % % Titre='Azimuthal Polar Plot';
        % % title(sta);

        % % colorbar
        % %Cmin=0.1E-19;
        % %Cmax=3E-19;
        % %set(gca,'CLim',[Cmin Cmax]);
        % % CB=colorbar('YTickLabel',[]);
        % % axes(CB);
        % ylabel('|10*log10[TF�]|');
        % % % a fixer si comparaison entre capteurs
        % % set(CB,'YTicksLabel',[]);

        % % %Save
        % %data=datestr(DVec(ite,:),'yyyymmdd');
        % %ora=datestr(DVec(ite,:),'HHMMSS');
        % varname=[filename(7:19) '_az'];   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % %save(varname, 'Super_azimuth', 'theta', 'f');
        % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%5

        % saveas(gcf,[varname,'.jpg'])   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % saveas(gcf,[varname,'.fig'])

        % clear xx yy Super_azimuth    %%%%%%%%%%%%%%%

        % close all
        % clear -FilList -ite -TOT -Site -Plan
        clearvars -except filelist TOT ite TOT Site Plan fmax_limit massimi theta f DVec FS savedir network station year location channel
        close all
    end

    % cd('E:\Valeria\CERVINO\MH36\AZIMUTH_2015_2025')
    % save Massimi massimi theta f DVec
    savename=["azimuth_" + fmax_limit + "hz_" + station + "." + location + "." + channel + "." + year + ".mat"]
    % savename=["azimuth_bp_" + fmax_limit + "hz_" + station + "." + location + "." + channel + "." + year + ".mat"]
    save(savedir + "/" + savename, "massimi", "theta", "f", "DVec")
end
    
