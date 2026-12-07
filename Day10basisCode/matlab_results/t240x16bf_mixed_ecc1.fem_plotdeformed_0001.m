 % Plotting Un-Deformed and Deformed Structure
 close all
 clear all
 t240x16bf_mixed_ecc1.fem_plotdeformed_data0001;
 % Make plot
 figure
 set(gcf,'Name','Deformed')
 subplot(2,1,2); hold on
 XX=X(:,1)+D(1:2:end); XY=X(:,2)+D(2:2:end);
 if ~isempty(IXQ), patch('Faces',IXQ,'Vertices',[XX XY],...
   'FaceColor',[1 1 0],'EdgeColor','k'); end
 if ~isempty(IXL), plot(transpose(XX(IXL)),transpose(XY(IXL)),...
   'LineWidth',1.5,'Color','b'); end
 title('Deformed'); axis equal;
 xaxes = get(gca,'xlim'); yaxes = get(gca,'ylim'); axis off;
 subplot(2,1,1); hold on
 if ~isempty(IXQ), patch('Faces',IXQ,'Vertices',X(:,1:2),...
   'FaceColor',[1 1 0],'EdgeColor','k'); end
 if ~isempty(IXL), plot(transpose(X(IXL,1)),transpose(X(IXL,2)),...
   'LineWidth',1.5,'Color','b'); end
 title('Undeformed');
 axis([min(xaxes(1),min(X(:,1))) max(xaxes(2),max(X(:,1)))...
   min(yaxes(1),min(X(:,2))) max(yaxes(2),max(X(:,2)))]);
 axis equal; axis off;
 hold off
 set(gcf,'color',[ 1  1 1]);
