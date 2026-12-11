function [fpr, tpr, auc] = roc_auc(p, y)
% ROC_AUC  ROC-görbe és a görbe alatti terület. p: pozitív osztály valószínűsége, y: 0/1.
[~, o] = sort(p, 'descend');  ys = y(o);
tpr = [0; cumsum(ys)/sum(ys)];  fpr = [0; cumsum(1 - ys)/sum(1 - ys)];
auc = trapz(fpr, tpr);
end
