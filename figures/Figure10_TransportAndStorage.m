function fig=Figure10_TransportAndStorage()
% Recalculate cumulative transport, river inputs and interior storage.
cfg=openresearch_config();
[D,C]=budgetData(cfg,true);
fig=plotBudgetTransport(cfg,D,C,mfilename);
end
