function [ stop ] = outfun( x, optimValues,state, p, t, N, p1, p2, bc )
%output function
stop = false;
%x2 = addBoundaryData(x,N);
x2 = addNonUnifBoundaryData( x,p1,p2,bc );
if state == 'init'
    hFig = figure();
end
%Don't need to draw plots (JMS)
%pdeplot(p,[],t,'xydata',x2','xystyle','interp','zdata',x2','zstyle','continuous','colorbar','off','mesh','on');
%drawnow %updates figures in real-time

xtemp = x;
%hObject=uicontrol('Parent',hFig,'Style','pushbutton','String','Stop','Units','normalized','Position',[0.0 0.0 0.1 0.1],'Visible','on');
%stop = getappdata(hObject,'optimstop');
%disp(stop)
end

