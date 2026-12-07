 % Plotting Element Values
 close all
 clear all
 t240x16bf_mixed_ecc3.fem_plotelements_data_0002;
 % Determine colorscale
 colormap('jet'); cmap = jet(256);
 allv = [plotvalQ; plotvalL];
 vmin = min(allv); vmax = max(allv);
 if vmax == vmin, vmax = vmin + 1; end
 % Make plot
 title('Normal stress')
 hold on
 if ~isempty(IXQ), patch('Faces',IXQ,'Vertices',X(:,1:2),...
   'CData',plotvalQ,'FaceColor','flat','EdgeColor','k'); end
 for i = 1:size(IXL,1)
   ic = floor((plotvalL(i)-vmin)/(vmax-vmin)*255)+1;
   plot(X(IXL(i,:),1),X(IXL(i,:),2),'LineWidth',2,'Color',cmap(ic,:));
 end
 clim([vmin vmax]);
 axis equal;
 axis off;
 colorbar;
 hold off
 set(gcf,'color',[ 1  1 1]);
