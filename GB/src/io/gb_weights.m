function w=gb_weights(A,year)
source=bw_zip_get(A,sprintf('weights_ICE_TD_%d.csv',year));
W=bw_weighed_bogie_loads(year,fileparts(source));
w=W.bogie_load_kN(:);
end
