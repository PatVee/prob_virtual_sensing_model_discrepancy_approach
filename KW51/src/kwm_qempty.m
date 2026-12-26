function q=kwm_qempty(nbogies)
nbogies=double(nbogies);
a=[132 131.4 116.8 116.4 94.7 94.6 94.6 94.7 116.4 116.8 131.4 132]';
q=repmat((a(1:2:end)+a(2:2:end))/200,nbogies/6,1);
end
