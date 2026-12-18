function resu=blanch(trace,f1,f2,fe)
% fe=fe*1000;
% f1=f1*1000;
% f2=f2*1000;
freq=fe/length(trace):fe/length(trace):fe;
freq_int=[f1 f2]; %mHz
[I J]=find(freq>=freq_int(1) & freq<=freq_int(2));
index1=J(1);
index2=J(end);clear I J;
delta_index=max(3,round(abs(index2-index1)/100));

normalisation=zeros(1,length(trace));
normalisation(index1:index2)=1;
normalisation(index1-delta_index+1:index1)=.5*(sin([-1:2/(delta_index-1):1]*pi/2)+1);
normalisation(index2:index2+delta_index-1)=.5*fliplr(sin([-1:2/(delta_index-1):1]*pi/2)+1);
normalisation=normalisation+flipud(normalisation);

% resu=real(ifft(fft(trace)./abs(fft(trace)).*normalisation));
resu=real(ifft(fft(trace)./abs(fft(trace)).*normalisation'));