function [nvols, TR] = qc_bold_info(f)
% Number of volumes and TR of a .nii or .nii.gz file, reading only its header.
% TR comes from the .json file next to the image when there is one, else from the header. NaN when unknown.

nvols = NaN;  TR = NaN;
f = char(f);
h = [];
if endsWith(f, '.gz')
    % Java can stream the first bytes; gunzip would unpack the whole image
    if usejava('jvm')
        z = java.util.zip.GZIPInputStream(java.io.FileInputStream(java.io.File(f)));
        h = zeros(1, 348, 'uint8');
        for i = 1:348, h(i) = z.read(); end
        z.close();
    end
else
    fid = fopen(f, 'r');
    if fid > 0, h = fread(fid, 348, '*uint8')';  fclose(fid); end
end

if numel(h) == 348
    swap = typecast(h(1:4), 'int32') ~= 348;
    dim = typecast(h(41:56), 'int16');  pix = typecast(h(77:108), 'single');
    if swap, dim = swapbytes(dim);  pix = swapbytes(pix); end
    if dim(1) >= 4, nvols = double(dim(5)); else, nvols = 1; end
    u = bitand(h(124), 56);                       % xyzt_units: 8 = s, 16 = ms
    TR = double(pix(5));
    if u == 16, TR = TR / 1000; end
    if TR <= 0, TR = NaN; end
end

j = regexprep(f, '\.nii(\.gz)?$', '.json');
if isfile(j)
    try
        J = jsondecode(fileread(j));
        if isfield(J, 'RepetitionTime') && isnumeric(J.RepetitionTime) && J.RepetitionTime > 0, TR = J.RepetitionTime; end
    catch
    end
end
end
