function generate_literature_evidence_xlsx()
%GENERATE_LITERATURE_EVIDENCE_XLSX Convert verified Literature_Evidence_Matrix.csv to native .xlsx
csvPath = 'D:\JNAMT\02_Literature_Review\Reference_Database\Literature_Evidence_Matrix.csv';
xlsxPath = 'D:\JNAMT\02_Literature_Review\Reference_Database\Literature_Evidence_Matrix.xlsx';
opts = detectImportOptions(csvPath, 'TextType', 'char', 'Encoding', 'UTF-8');
T = readtable(csvPath, opts);
writetable(T, xlsxPath, 'Sheet', 'Evidence_Matrix');
fprintf('Generated Literature_Evidence_Matrix.xlsx (%d verified studies, %d columns)\n', height(T), width(T));
end
