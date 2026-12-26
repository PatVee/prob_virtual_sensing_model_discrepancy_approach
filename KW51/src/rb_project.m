function v=rb_project(x,t,ts,cut)
v=kw51_filter(x,cut,1/median(diff(t)));v=v-median(v(t>=0&t<1,:),1);v=interp1(t,v,ts,'linear');
end
