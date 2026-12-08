function [  ] = plotfunc( p,t,u )

pdeplot(p,[],t,'xydata',u','xystyle','interp','zdata',u','zstyle','continuous','colorbar','off','mesh','on');

end

