%Fonction clipping
%Seuillage au-dessus d'un seuile de std_range*ecart type du signal
%P. Bottelin, fév 2012

function [trace_clipped]= func_clipping(trace,std_range);

%Calcul des parametres initiaux
trace_clipped=trace;
ecart_type=std(abs(trace));
seuil_pos=ecart_type*std_range;
seuil_neg=-seuil_pos;

while any((trace_clipped>seuil_pos)|(trace_clipped<seuil_neg))
    %Seuillage des valeurs positives
    Array_replace_pos=find(trace_clipped>seuil_pos);
    trace_clipped(Array_replace_pos)=seuil_pos;
    %Seuillage des valeurs negatives
    Array_replace_neg=find(trace_clipped<seuil_neg);
    trace_clipped(Array_replace_neg)=seuil_neg;
    %Recalcul des parametres
    ecart_type=std(abs(trace_clipped));
    seuil_pos=ecart_type*std_range;
    seuil_neg=-seuil_pos;
end
end

