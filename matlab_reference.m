function matlab_reference(casesCsv, outDir, nisRoot, solarMins)
% Reference run of the siteSolarAngleCheck.m logic (no GUI) for Python validation.
%   casesCsv  : CSV with columns site,lat,lon,elev,utc_offset,year,num_days
%   outDir    : folder for results
%   nisRoot   : path to NIS_test_code (for deltaT and function library)
%   solarMins : vector of minimum elevations, default [30 35 40 45]
% Per case it writes <year>_<site>_El<min>.txt (window list in the script's
% format) and <year>_<site>_solEl.csv (jd, solar elevation).

if nargin < 4, solarMins = [30 35 40 45]; end
addpath(genpath(nisRoot));
bPath = fullfile(nisRoot, 'calFileLib', 'deltaT');
if ~exist(outDir, 'dir'), mkdir(outDir); end

cases = readtable(casesCsv, 'TextType', 'string');
minInt = 10; month = 1; day = 1; temperature = 30;

for c = 1:height(cases)
    site = char(cases.site(c)); lat = cases.lat(c); lon = cases.lon(c);
    elev = cases.elev(c); utcOffset = cases.utc_offset(c);
    year = cases.year(c); numDays = cases.num_days(c);

    pressure = 1.0*exp(-(elev/7000))*1013.25;
    arraySize = (numDays*1440)/minInt;
    addMinutes = (0:arraySize-1)'*minInt;
    startDate = datenum(year,month,day,utcOffset,0,0);
    dateTimes = nan(arraySize,1);
    for i = 1:arraySize
        dateTimes(i) = addtodate(startDate, addMinutes(i), 'minute');
    end
    dateTimes = datestr(dateTimes, 31);
    jd = calcJulianDate(dateTimes);

    [~, solZN, ~] = compute_solar_ephemeris_v2(bPath, filesep, jd, lat, lon, ...
                                               elev, pressure, temperature);
    solZN(solZN>90) = 90;
    solEl = 90 - solZN;

    fid = fopen(fullfile(outDir, sprintf('%d_%s_solEl.csv', year, site)), 'w');
    fprintf(fid, '%.10f,%.10f\n', [jd(:) solEl(:)]');
    fclose(fid);

    for solarMin = solarMins
        IXmin = solEl>=solarMin;
        srtTimeMin = dateTimes(find(diff(IXmin) == 1) + 1, :);
        endTimeMin = dateTimes(find(diff(IXmin) == -1), :);
        fid = fopen(fullfile(outDir, sprintf('%d_%s_El%d.txt', year, site, solarMin)), 'w');
        fprintf(fid, '%s\t%s\n', 'Minimum Starting Time','Minimum Ending Time');
        for i = 1:max(size(srtTimeMin,1), size(endTimeMin,1))
            s = ''; e = '';
            if i <= size(srtTimeMin,1), s = srtTimeMin(i,:); end
            if i <= size(endTimeMin,1), e = endTimeMin(i,:); end
            fprintf(fid, '%s\t%s\n', s, e);
        end
        fclose(fid);
    end
    fprintf('done %s %d\n', site, year);
end
end
