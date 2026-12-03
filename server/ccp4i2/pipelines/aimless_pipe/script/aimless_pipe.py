import os
import sys

from lxml import etree as lxml_etree

from ccp4i2.core import CCP4Utils
from ccp4i2.core.CCP4Data import CString
from ccp4i2.core.CCP4PluginScript import CPluginScript
from ccp4i2.pipelines.aimless_pipe.script.aimless_cifstats import CifStatsExtractFromXML
from ccp4i2.pipelines.aimless_pipe.script.aimless_pipe_utils import CellCheck


class aimless_pipe(CPluginScript):

    TASKNAME = 'aimless_pipe'
    PERFORMANCECLASS = 'CDataReductionPerformance'
    ERROR_CODES = {
        201 :{'description':'Pointless failed'},
        202 :{'description':'Aimless failed'},
        203 :{'description':'Ctruncate failed'},
        204 :{'description':'FreeR  failed'},
        205 :{'description':'Data useless'}
        }
    PURGESEARCHLIST =  [[ 'ctruncate%*/hklout.mtz', 0],
                        [ 'aimless%*/*.xmgr', 1]
                        ]

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def validity(self):
        """Validate, filtering CELL errors and enforcing HKLIN_REF when needed.

        CELL parameters are populated from UNMERGEDFILES at runtime (in
        process()), so validation errors for undefined CELL values are
        not meaningful to the user and are filtered out.

        When MODE=MATCH and REFERENCE_DATASET=HKL, HKLIN_REF is required
        but not enforced by the .def.xml, so we add a custom error.
        """
        from ccp4i2.core import CCP4ErrorHandling

        error = super(aimless_pipe, self).validity()

        # Filter out CELL validation errors — CELL is filled at runtime
        filtered = CCP4ErrorHandling.CErrorReport()
        for err in error.getErrors():
            err_name = err.get('name', '')
            if 'controlParameters.CELL.' in err_name:
                continue
            filtered.append(
                err.get('class', ''),
                err.get('code', 0),
                err.get('details', ''),
                err.get('name', ''),
                err.get('severity', 0)
            )

        # When MODE=MATCH, a reference dataset is required.
        # If the user chose HKL, HKLIN_REF must be set.
        mode = str(self.container.controlParameters.MODE) \
            if self.container.controlParameters.MODE.isSet() else ''
        ref_type = str(self.container.controlParameters.REFERENCE_DATASET) \
            if self.container.controlParameters.REFERENCE_DATASET.isSet() else ''

        if mode == 'MATCH' and ref_type == 'HKL':
            if not self.container.inputData.HKLIN_REF.isSet():
                filtered.append(
                    'CObsDataFile',
                    200,
                    'Reference reflection file must be set when '
                    'mode is "Match to reference" and reference '
                    'data type is "Reflection list"',
                    'aimless_pipe.container.inputData.HKLIN_REF',
                    CCP4ErrorHandling.SEVERITY_ERROR
                )

        if mode == 'MATCH' and ref_type == 'XYZ':
            if not self.container.inputData.XYZIN_REF.isSet():
                filtered.append(
                    'CPdbDataFile',
                    201,
                    'Reference coordinate file must be set when '
                    'mode is "Match to reference" and reference '
                    'data type is "Coordinates"',
                    'aimless_pipe.container.inputData.XYZIN_REF',
                    CCP4ErrorHandling.SEVERITY_ERROR
                )

        # mmCIF files: only one input file is supported because the
        # block selection (MMCIF_SELECTED_BLOCK) is a single scalar.
        # TODO: extend or specialise CImportUnmerged to carry a
        # per-entry selectedBlock so multiple mmCIF inputs can each
        # specify their own block.
        unmerged_list = self.container.inputData.UNMERGEDFILES
        mmcif_count = 0
        for entry in unmerged_list:
            if hasattr(entry, 'file') and entry.file.isSet():
                path = str(entry.file.fullPath) if entry.file.fullPath else ''
                if path.lower().endswith(('.cif', '.mmcif')):
                    mmcif_count += 1
        if mmcif_count > 0 and len(unmerged_list) > 1:
            filtered.append(
                self.TASKNAME,
                202,
                'Only a single input file is supported when the '
                'input is mmCIF format. Multiple mmCIF inputs '
                'cannot each specify separate block selections.',
                'aimless_pipe.container.inputData.UNMERGEDFILES',
                CCP4ErrorHandling.SEVERITY_ERROR
            )

        # The same file twice is the same data merged with themselves: the
        # list starts with an empty row, agents added a second row beside it
        # and then filled the empty one with the same file to clear its
        # error. VapD (F 4 3 2) came out in P 1, CDK4 in the wrong Laue
        # group (gpt-oss, round r1-baseline: four of fifteen runs).
        seen = {}
        for i, entry in enumerate(unmerged_list):
            if not (hasattr(entry, 'file') and entry.file.isSet()):
                continue
            path = str(entry.file.fullPath) if entry.file.fullPath else ''
            try:
                size = os.path.getsize(path)
            except OSError:
                size = None
            keys = [('path', os.path.realpath(path)) if path else None,
                    ('name', os.path.basename(path), size) if path and size is not None else None]
            if hasattr(entry.file, 'dbFileId') and entry.file.dbFileId.isSet():
                keys.append(('id', str(entry.file.dbFileId)))
            first = next((seen[k] for k in keys if k is not None and k in seen), None)
            if first is not None:
                # The same file in two rows with different batch selections
                # is a legitimate way to split a sweep: advice, not a stop
                def selection(e):
                    sel = getattr(e, 'excludeSelection', None)
                    return str(sel) if sel is not None and sel.isSet() else ''
                same_selection = selection(entry) == selection(unmerged_list[first])
                filtered.append(
                    self.TASKNAME,
                    204,
                    f'Entries {first + 1} and {i + 1} of UNMERGEDFILES are the same file '
                    f'({os.path.basename(path)}, same name and size)'
                    + (': the data would be merged with themselves. Give each file once; '
                       'remove the extra entry.' if same_selection else
                       ' with different batch selections: meant as one sweep split in two?'),
                    'aimless_pipe.container.inputData.UNMERGEDFILES',
                    CCP4ErrorHandling.SEVERITY_ERROR if same_selection else CCP4ErrorHandling.SEVERITY_WARNING
                )
                break
            for k in keys:
                if k is not None:
                    seen[k] = i

        # The resolution cutoff is estimated by phaser_analysis, so asking
        # for one with the analysis turned off cannot be honoured. The
        # pipeline silently drops AUTOCUTOFF in that case (process(), "can't
        # do AUTOCUTOFF without Phaser"), which is the worst of both: the
        # user believes their data were cut where the data stop, and they
        # were not. Say so instead of discarding the instruction to a
        # print(). Advisory, not blocking: the run is still a valid one,
        # it just will not do the thing that was asked for.
        if self.container.controlParameters.AUTOCUTOFF and \
           not self.container.controlParameters.DOPHASERANALYSIS:
            filtered.append(
                self.TASKNAME,
                203,
                'Estimating the resolution cutoff needs the Phaser '
                'analysis, which is switched off, so no cutoff will be '
                'applied and the data will be scaled to their full '
                'recorded resolution. Switch the Phaser analysis on, or '
                'set an explicit resolution range.',
                'aimless_pipe.container.controlParameters.AUTOCUTOFF',
                CCP4ErrorHandling.SEVERITY_WARNING
            )

        return filtered

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process(self):
      self.rootXML = lxml_etree.Element('AIMLESS_PIPE')
      # Start up
      print("### Starting aimless pipeline ###")

      unsetData = self.checkInputData()
      if len(unsetData)>0:
         self.reportStatus(CPluginScript.FAILED)
         return CPluginScript.FAILED

      self.fatalError = None

      # Set by process_finish. This pipeline reports its verdict from deep
      # inside a chain of ordinary calls, all of which return, so every
      # caller up the chain has to know not to carry on afterwards.
      self._pipelineFinished = False

      self.aimless1xml = None
      self.phaser_analysisxml = None
      self.phaser_analysis1xml = None

      # Set parameters to control run
      self.doPhaserAnalysis = self.container.controlParameters.DOPHASERANALYSIS

      self.process_pointless()

      # Return the status that was set by reportStatus() in process_finish()
      return self.get_status() if self.get_status() is not None else CPluginScript.SUCCEEDED

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process_pointless(self):

      print("### Running pointless ###")
      #print self.container.inputData

      nfiles = len(self.container.inputData.UNMERGEDFILES)
      for i in range(nfiles):
          if not self.container.inputData.UNMERGEDFILES[i].file.fileContent.knowncell:
              self.container.controlParameters.CELL = self.container.inputData.UNMERGEDFILES[i].cell

      #print "SCALING_PROTOCOL",self.container.controlParameters.SCALING_PROTOCOL
      # Run pointless
      self.pointless = self.makePluginObject('pointless')
      self.pointless.container.inputData.copyData(self.container.inputData,['UNMERGEDFILES'])
      if self.container.inputData.HKLIN_REF:
          self.pointless.container.inputData.copyData(self.container.inputData,['HKLIN_REF'])
      if self.container.inputData.XYZIN_REF:
          self.pointless.container.inputData.copyData(self.container.inputData,['XYZIN_REF'])

      self.pointless.container.controlParameters.copyData \
        (self.container.controlParameters,
         ['EXCLUDE_BATCH','EXCLUDED_BATCHES',
          'POINTLESS_USE_RESOLUTION_RANGE', 'RESOLUTION_RANGE',
          'ISIGLIMIT','CCHALFLIMIT','TOLERANCE','MODE','SET_SETTING',
          'CHOOSE_MODE','CHOOSE_SOLUTION_NO','CHOOSE_LAUEGROUP','CHOOSE_SPACEGROUP',
          'REINDEX_OPERATOR','CELL','WAVELENGTH','RUN_MODE','RUN_BATCHLIST',
          'REMOVE_LATTICE_CENTERING','LATTICE_CENTERING',
          'KEEP_LATTICE_CENTERING','LATTICE_CENTERING_THRESHOLD',
          'ALLOW_NONCHIRAL',
          'MMCIF_SELECTED_BLOCK'])
      # Map REFERENCE_DATASET: aimless_pipe uses HKL/XYZ, pointless uses HKL_MERGED/HKL_UNMERGED/XYZ
      # XYZ is compatible, HKL maps to HKL_MERGED (the default reference type for merged data)
      if self.container.controlParameters.REFERENCE_DATASET.__str__() == 'XYZ':
          self.pointless.container.controlParameters.REFERENCE_DATASET.set('XYZ')
      elif self.container.controlParameters.REFERENCE_DATASET.__str__() == 'HKL':
          self.pointless.container.controlParameters.REFERENCE_DATASET.set('HKL_MERGED')

      self.process_cycle_aimless(self.pointless.process())

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process_cycle_aimless(self,status):
    # Check Pointless ran OK, if so pick up its XML
    # Loop process_aimless once or twice, depending on AUTOCUTOFF
        print("process_cycle_aimless = ", status)
        if status == CPluginScript.FAILED:
            print("failed in Pointless", status)
            self.fatalError = [201, 'Pointless failed', status]
            print("failed")
            self.process_finish(CPluginScript.FAILED)
            self.reportStatus(status)
            return

        try:
            pointlessXMLPath = self.pointless.makeFileName('PROGRAMXML')
            pointlessEtree = lxml_etree.parse(pointlessXMLPath)
            self.rootXML.append(pointlessEtree.getroot())
            with open (self.makeFileName('PROGRAMXML'),"w") as outputXML:
                CCP4Utils.writeXML(\
                    outputXML,lxml_etree.tostring(self.rootXML,
                                             pretty_print=True,
                                             encoding='unicode'))
        except:
            pass

        # Loop aimless runs
        self.AUTOCUTOFF = self.container.controlParameters.AUTOCUTOFF
        # option XML from 1st Aimless run, set if Aimless was run twice

        if self.AUTOCUTOFF and self.container.controlParameters.RESOLUTION_RANGE:
            # Probably doesn't make sense to do AUTOCUTOFF if resrange is expicit
            pass  ##  place holder if needed

        if not self.doPhaserAnalysis:
            print("Set AUTOCUTOFF off because doPhaserAnalysis is off")
            self.AUTOCUTOFF = False   # can't do AUTOCUTOFF without Phaser
        
        # Becomes True if AUTOCUTOFF set and 2nd Aimless run was done
        #   2nd run is not done if data go to the maximum resolution anyway
        self.cutoffdone = False
        
        aimlessruncount = [2]   # no autocutoff, just do "2nd" Aimless
        if self.AUTOCUTOFF:
            aimlessruncount = [1,2];  # autocutoff, maybe do two runs
            
        # this will be set > 0 if a 2nd Aimless was run
        self.highrescutoff = -1.0
      
        for self.aimlessruncount in aimlessruncount:
            self.process_aimless()
            if self._pipelineFinished:
                # Finishing inside process_aimless unwinds to here rather
                # than ending the job, so without this a first Aimless run
                # that completed the pipeline -- because the data already
                # reach the edge, or because they were declared hopeless --
                # was followed by a second run of Aimless, phaser_analysis
                # and ctruncate, whose results then replaced the first.
                break

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process_aimless(self):
        # aimlessruncount = 1 for initial run to get resolution llimit
        #                 = 2 for final run, even if only one
        print("***### Running aimless ", self.aimlessruncount, "###")

        try:
            # Run aimless to edit model
            self.aimless = self.makePluginObject('aimless')
            # Copy all relevant parameters from GUI to Aimless script
            self.aimless.container.controlParameters.copyData \
             (self.container.controlParameters,
         ['REFERENCE_DATASET', 'REFERENCE_FOR_AIMLESS',
          'EXCLUDE_BATCH','EXCLUDED_BATCHES',
          'ACCEPT_OVERLOADS','ACCEPT_EDGES','ACCEPT_XDS_MISFITS',
          'SCALING_PROTOCOL','BFACTOR_SCALE','SCALES_ROTATION_TYPE',
          'SCALES_ROTATION_SPACING','SCALES_ROTATION_NBINS',
          'SCALES_BROTATION_TYPE','SCALES_BROTATION_SPACING',
          'SCALES_BROTATION_NBINS',
          'SCALES_SECONDARY_NSPHHARMONICS',
          'SCALES_TILETYPE','SCALES_NTILEX','SCALES_NTILEY',
          'OUTLIER_OVERRIDE','OUTLIER_EMAX',
          'OUTLIER_SDMAX','OUTLIER_SDMAX2',
          'OUTLIER_SDMAXALL','OUTLIER_SDMAXALL_ADJUST','OUTLIER_COMBINE',
          'RUN_MODE', 'RUN_BATCHLIST',
          'SDCORRECTION_OVERRIDE','SDCORRECTION_REFINE','SDCORRECTION_FIXSDB',
          'SDCORRECTION_OPTIONS','SDCORRECTION_DAMP','SDCORRECTION_SIMILARITY_SDFAC',
          'SDCORRECTION_SIMILARITY_SDB','SDCORRECTION_SIMILARITY_SDADD',
          'SDCORRECTION_SET',
          'SDCORRECTION_SDFAC','SDCORRECTION_SDB','SDCORRECTION_SDADD',
          'SDCORRECTION_TIESDB_SD',
          'INTENSITIES_OVERRIDE','INTENSITIES_OPTIONS',
          'PARTIALS_TEST','PARTIALS_FRACLOW','PARTIALS_FRACHIGH',
          'PARTIALS_CHECK','PARTIALS_SCALE','PARTIALS_SCALE_MIN',
          'SCALING_DETAILS','CYCLES_FLAG','CYCLES_N',
          'PARALLEL','PARALLEL_MODE','NPROC','FRACPROC',
          'SELECT1','SELECT_IOVSDMIN','SELECT2','SELECT_EMIN',
          'REFINE_REFERENCE',
          'TIE_ROTATION','TIE_ROTATION_SD',
          'TIE_BFACTOR','TIE_BFACTOR_SD',
          'TIE_SURFACE','TIE_SURFACE_SD',
          'TIE_BZERO','TIE_BZERO_SD','ONLYMERGE',
          'CCMINIMUM', 'CCANOMMINIMUM', 'ISIGMINIMUM'
          ])

            self.aimless.container.inputData.copyData \
                (self.container.inputData,
                 ['HKLIN_REF', 'XYZIN_REF'])
            self.aimless.container.controlParameters.OUTPUT_MODE.set([CString('MERGED')])
            if self.container.controlParameters.OUTPUT_UNMERGED:
                if self.container.controlParameters.ORIGINAL_HKL:
                    self.aimless.container.controlParameters.OUTPUT_MODE.set([CString('MERGED'),CString('UNMERGED'),CString('ORIGINAL')])
                else:
                    self.aimless.container.controlParameters.OUTPUT_MODE.set([CString('MERGED'),CString('UNMERGED')])

            #print("**4 ", self.aimless.container.controlParameters.OUTPUT_MODE)

            self.aimless.container.inputData.UNMERGEDFILE.set(self.pointless.container.outputData.MTZUNMERGEDOUT)

            if self.aimlessruncount == 1:
                # Optional 1st run to get resolution limit
                self.aimless.container.controlParameters.copyData (\
                    self.container.controlParameters,
                    ['RESOLUTION_RANGE'])  #  Input range if set
            else:
                # 2nd or only run. Copy the user's range first in either
                # case: an estimated cutoff replaces the high-resolution
                # end of it and nothing else. Setting .end alone on a
                # container nobody had copied into silently dropped an
                # explicit low-resolution limit, so asking for a resolution
                # range and an automatic cutoff together lost the range.
                self.aimless.container.controlParameters.copyData (\
                  self.container.controlParameters,
                  ['RESOLUTION_RANGE'])  #  Input range if set
                if self.AUTOCUTOFF and self.highrescutoff > 0.0:
                    # high-resolution limit estimated by the 1st run
                    self.aimless.container.controlParameters.RESOLUTION_RANGE.end.set(self.highrescutoff)

            print("**starting aimless")
            self.process_post_aimless(self.aimless.process())
        except Exception as e:
            # failed in Aimless
            print("Aimless error")
            self.appendErrorReport(code=39, details=str(e), cls=CPluginScript)
            self.fatalError = [202, 'Aimless failed', CPluginScript.FAILED]
            self.process_finish(CPluginScript.FAILED)
            return

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process_post_aimless(self,status):
        print("^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^"); sys.stdout.flush()
        print('process_post_aimless', status)
        if status == CPluginScript.FAILED:
            print("**aimless failed")
            self.fatalError = [202, 'Aimless failed', status]
            self.process_finish(CPluginScript.FAILED)
            self.reportStatus(status)
            import traceback
            traceback.print_exc()
            return

        # print("** process_post_aimless self.aimlessruncount self.aimlessruncount:",
        #  self.aimlessruncount)

        # aimless has finished, and produced an output file for each dataset
        self.ndatasets = len(self.aimless.container.outputData.MTZMERGEDOUT)

        #  Check for Aimless indicating complete disaster
        docheck = False
        if self.AUTOCUTOFF:
            if self.aimlessruncount == 1:
                docheck = True
        else:
           if self.aimlessruncount == 2:
               docheck = True
        # docheck True if first or only Aimless
        
        if docheck:
            # Test for complete hopelessness
            OK = True
            self.aimless1xml =\
              CCP4Utils.openFileToEtree(self.aimless.makeFileName( 'PROGRAMXML' ) )
            message = self.checkaimlessresult(self.aimless1xml)

            self.disastermessage = None
            if message is not None:
                self.disastermessage = message
                self.fatalError = [205, 'Very poor data', status]
                # Exit pipeline. process_finish returns, so the return
                # here is what stops it: without it the pipeline carried
                # on into phaser_analysis and ctruncate with data it had
                # just declared hopeless.
                self.process_finish(CPluginScript.UNSATISFACTORY)
                return

        if self.aimlessruncount == 2:
            # Final or only run, do phaser analysis
            print("**end of final aimless")
            self.process_phaseranalysis()
        else:
            # Optional 1st Aimless run to get resolution limit
            # Save XML for later use
            print("**1st Aimless")

            try:
                self.aimless1xml = CCP4Utils.openFileToEtree(self.aimless.makeFileName( 'PROGRAMXML' ) )
            except:
                self.aimless1xml = lxml_etree.Element('AIMLESS')

            # Run phaser_analysis to get resolution limit estimate
            # Return:
            #   anygood     True if data go to edge, so no 2nd Aimless run needed
            #   maxres      Resolution cutoff for 2nd Aimless run if wanted
            first = True
            anygood, maxres = self.analyseResolution()

            if anygood:
                self.cutoffdone = False
                self.highrescutoff = -1.0  # flag that 2nd Aimless was not done
                self.process_phaseranalysis()  # go directly to phaser_analysis
                # process_phaseranalysis runs the whole rest of the pipeline
                # and returns, so this return is what makes "no second run"
                # mean it. Falling through overwrote both flags just set,
                # and the second Aimless then applied a cutoff that this
                # branch exists to say was not needed.
                return

            # Get high resolution limit for 2nd run,
            # choose the best if > 1 datasets
            self.highrescutoff = maxres
            self.cutoffdone = True
            print("Resolution limit from 1st Aimless run ", self.highrescutoff)
        
        return  # for 2nd Aimless run
        
    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process_phaseranalysis(self):
        # If after 2nd or only Aimless run, run phaser_analysis on Aimless
        # output files
        # For autocutoff mode, if the 1st Aimless run was accepted, then
        # there is no need to run phaser_analysis again
        if self.aimlessruncount == 2:
            # After second or only Aimless run
            if self.doPhaserAnalysis:
                self.analyseAgain()

        self.process_cycle_ctruncate()

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process_cycle_ctruncate(self):
      print('process_cycle_ctruncate')

      self.ndatasets_processed = 0
      self.ndatasets_failed = 0

      import shutil

      # Copy any unmerged files to main directory
      nunmerged = len(self.aimless.container.outputData.MTZUNMERGEDOUT)
      #print "Nunmerged",nunmerged
      out = self.container.outputData

      for unmergedfile in self.aimless.container.outputData.MTZUNMERGEDOUT:
          # Loop unmerged output files if any, one per dataset
          # filename in subjob
          fname = os.path.split(str(unmergedfile))[1]

          # File content to get datasetName
          from ccp4i2.core.CCP4XtalData import CUnmergedDataContent
          unmergedcontent = CUnmergedDataContent()
          unmergedcontent.loadFile(unmergedfile.fullPath)
          dname = str(unmergedcontent.datasetName)
          # Before August 2017: xname is wrongly swapped with pname,
          #   fixed, but don't use it for now
          xname = unmergedcontent.crystalName

          # Add to UNMERGEDOUT
          out.UNMERGEDOUT.append(out.UNMERGEDOUT.makeItem())
          outfile = os.path.join(self.workDirectory,fname)
          out.UNMERGEDOUT[-1].setFullPath(outfile)
          out.UNMERGEDOUT[-1].annotation = \
             'Scaled unmerged data: ' + dname
          #print "outfile",out.UNMERGEDOUT[-1]
          #print out.UNMERGEDOUT[-1].fullPath
          shutil.move(str(unmergedfile), str(out.UNMERGEDOUT[-1].fullPath))
          
      self.collectedCtruncateEtree = lxml_etree.Element('CTRUNCATES')
      for file in self.aimless.container.outputData.MTZMERGEDOUT:
         self.process_ctruncate(file)
         if self._pipelineFinished:
             # A failed dataset finishes the pipeline in
             # process_post_ctruncate, which returns, so without this the
             # remaining datasets were converted after the job had reported.
             break

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process_ctruncate(self,infile):

      print("### Running ctruncate on file %s ###" % infile)

      if not os.path.exists(infile.fullPath.get()):
         self.process_post_ctruncate(CPluginScript.FAILED)

      else:
        hkloutList = self.container.outputData.HKLOUT
        hkloutList.append(hkloutList.makeItem())
        filePath = os.path.join(self.workDirectory,'HKLOUT_'+str(self.ndatasets_processed)+'-observed_data.mtz')
        self.ctruncateOutputDataObject = hkloutList[-1]
        hkloutList[-1].setFullPath(filePath)
        from ccp4i2.core import CCP4XtalData
        hkloutList[-1].contentFlag = CCP4XtalData.CObsDataFile.CONTENT_FLAG_IPAIR
        try:
          name =  os.path.splitext(os.path.split(self.container.inputData.UNMERGEDFILES[len(hkloutList)-1].file.__str__())[1])[0]
          hkloutList[-1].annotation = 'Observed dataset '+str(len(hkloutList))+' from '+name       
        except:
          hkloutList[-1].annotation = 'Observed dataset '+str(len(hkloutList))

        # Run ctruncate to generate amplitudes
        self.ctruncate = self.makePluginObject('ctruncate')   
        self.ctruncate.container.inputData.HKLIN = infile
        # We assume standard labels from aimless
        self.ctruncate.container.inputData.ISIGI.I = "IMEAN"
        self.ctruncate.container.inputData.ISIGI.SIGI = "SIGIMEAN"
        self.ctruncate.container.inputData.ISIGIanom.Ip = "I(+)"
        self.ctruncate.container.inputData.ISIGIanom.SIGIp = "SIGI(+)"
        self.ctruncate.container.inputData.ISIGIanom.Im = "I(-)"
        self.ctruncate.container.inputData.ISIGIanom.SIGIm = "SIGI(-)"

        self.ctruncate.container.controlParameters.copyData(self.container.controlParameters,['NRES'])
        self.ctruncate.container.controlParameters.OUTPUTMINIMTZ = True
        self.ctruncate.container.controlParameters.OUTPUT_INTENSITIES = True

        self.ctruncate.container.outputData.OBSOUT.setFullPath(filePath)

        self.process_post_ctruncate(self.ctruncate.process())
        print("DONE Running ctruncate on file %s ###" % infile)
      
    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def process_post_ctruncate(self,status):
      # after each ctruncate run

      imeanoutPath = str(self.ctruncate.container.outputData.OBSOUT1)
      imeanoutList = self.container.outputData.IMEANOUT
      imeanoutList.append(imeanoutList.makeItem())
      msg = 'Mean intensities for twin refinement'
      if self.ndatasets > 1:
        msg += ' (dataset ' + str(len(self.container.outputData.IMEANOUT)) + ')'
      imeanoutList[-1].setFullPath(imeanoutPath)
      imeanoutList[-1].annotation = msg

      self.ndatasets_processed += 1
      if status == CPluginScript.FAILED:
         self.ndatasets_failed += 1
        
      print("Datasets processed so far: ",self.ndatasets_processed)
      print("Datasets failed so far: ",self.ndatasets_failed)

      if self.ndatasets_failed > 0:
          self.fatalError = [203, 'Ctruncate failed', status]
          self.process_finish(CPluginScript.FAILED)
          return
            
      #Catenate Ctruncate output
      latestCTruncateEtree = CCP4Utils.openFileToEtree(self.ctruncate.makeFileName('PROGRAMXML'))
      self.collectedCtruncateEtree.append(latestCTruncateEtree)
      # the last dataset so far
      crystalDatasedId = latestCTruncateEtree.xpath('//CrystalDatasetId')[-1].text 
      self.ctruncateOutputDataObject.annotation = crystalDatasedId
      #print "crystalDatasedId",crystalDatasedId
        
      #
      # this is called by each ctruncate process
      # on the last time, proceed to cad or terminate
      ## todo: cad step not implemented yet
      if self.ndatasets_processed == self.ndatasets:
         
         #for indx in range(len(self.container.outputData.HKLOUT)):
         #    self.container.outputData.HKLOUT[indx].annotation = 'Observed data set '+str(indx+1)
             
         self.process_finish(CPluginScript.SUCCEEDED)

    #  # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
    def process_finish(self,status):
      import os
      import shutil

      # Once only, as a backstop to the returns above. Every "exit the
      # pipeline" in this file unwinds back into the loop that called it,
      # so a second verdict would otherwise overwrite the first -- and,
      # since gleaning rides on the status, replace the outputs of the work
      # that should have ended the job with those of work that followed it.
      if getattr(self, '_pipelineFinished', False):
          print("process_finish called again with status", status,
                "- ignored, the pipeline has already reported")
          return
      self._pipelineFinished = True

      print("process_finish", status)
      xmlout = str( self.makeFileName( 'PROGRAMXML' ) )
      xmlroot = lxml_etree.Element("AIMLESS_PIPE")

      # fatalError may contain a list of [errornumber, message, status]
      #  for failures in Pointless or Aimless
      if self.fatalError is not None:
          errorxml = lxml_etree.Element('PIPELINE_ERROR')
          errorxml.text = self.fatalError[1]
          xmlroot.append(errorxml)

      # print("HKLIN_FORMAT")
      if self.container.inputData.HKLIN_FORMAT == "MMCIF":
          importXML = lxml_etree.Element('IMPORT_LOG')  # information about the import step
          self.makeMmcifXML(importXML)
          xmlroot.append(importXML)
          
      try:
          pointlessxml = CCP4Utils.openFileToEtree(self.pointless.makeFileName( 'PROGRAMXML' ) )
      except:
          pointlessxml = lxml_etree.Element('POINTLESS')
      xmlroot.append (pointlessxml)

      try:
          aimlessxml = CCP4Utils.openFileToEtree(self.aimless.makeFileName( 'PROGRAMXML' ) ) if self.aimless is not None else lxml_etree.Element('AIMLESS')
      except:
          aimlessxml = lxml_etree.Element('AIMLESS')

      haveaimless = False
      if hasattr(self,"aimless") and self.aimless is not None:  # True if self.aimless exists
          # Add ONLYMERGE flag if no scaling, for report
          if self.aimless.container.controlParameters.SCALING_PROTOCOL == 'ONLYMERGE':
              eom = lxml_etree.Element('ONLYMERGE')
              eom.text = "True"
              aimlessxml.append(eom)
          haveaimless = True
      else:
          print('** no aimless object')

      if haveaimless:
          if self.disastermessage is not None:
              self.addElement(aimlessxml, "DisasterMessage", self.disastermessage)
          self.aimlesstwice = False
          if self.highrescutoff > 0.0 and self.aimless1xml is not None:
              # Aimless has been run twice, add in XML for first run
              self.aimless1xml.tag = 'AIMLESS1'
              xmlroot.append (self.aimless1xml)
              self.aimlesstwice = True

          xmlroot.append (aimlessxml)
          # Add in Autocutoff element if present
          if self.AUTOCUTOFF:
              print("** adding autocutoff")
              xmlroot.append(self.autocutoffxml)
            
      # Add in PHASER_ANALYSES
      # 1st run if done
      if self.phaser_analysis1xml is not None:
          if self.highrescutoff > 0.0:
              self.phaser_analysis1xml.tag = 'PHASER_ANALYSES1'
          xmlroot.append (self.phaser_analysis1xml)
      # 2nd or sole run
      if self.phaser_analysisxml is not None:
          xmlroot.append (self.phaser_analysisxml)

      try:
          xmlroot.append (self.collectedCtruncateEtree)
      except:
          pass

      # ANALYSIS_MODE is set for import_merge task, to suppress FreeR generation
      if (self.fatalError is None) and not self.container.controlParameters.ANALYSIS_MODE:
        self.freerflag = None
        freeStatus, freerReportXML = self.runFreerflag()
        
        #Add freerflag status to the xmlout - this can be the usual SUCCEEDED,FAILED or
        #is 100 if failure in the mtzjoin stage (likely due to space group mismatch)
        e = lxml_etree.Element('FREERFLAG')
        e1= lxml_etree.Element('status')
        e1.text=str(freeStatus)
        e.append(e1)
        if freerReportXML is not None:
            e.append(freerReportXML)
        if self.freerflag is not None:
            freerxml = self.freerflag.getXML()
            if freerxml is not None:
                e.append(freerxml)
        xmlroot.append(e)

      # Build a tracked, unsplit COMPLETE_MTZ so the Export MTZ button can serve
      # the reconstructed reflection file directly (found by the generic
      # fallback) and it survives cleanup/project export. There is no single
      # unsplit file here - aimless splits observed data across datasets and
      # FreeR is generated separately - so recombine the primary observed
      # dataset with the FreeR column (gemmi, no cad binary). Observed data
      # first so it wins on any column-label clash.
      if self.container.outputData.XMLOUT.isSet():  # i.e. not import_merged
        try:
            self.buildCompleteMtz()
        except Exception as ex:
            # Non-fatal: export just falls back to the legacy reconstruct path.
            print('WARNING: aimless_pipe failed to build COMPLETE_MTZ:', ex)

      newXml = lxml_etree.tostring(xmlroot,pretty_print=True,encoding='unicode')
      xmlfile = open( xmlout, "w" )
      xmlfile.write(newXml)
      xmlfile.close()
      if self.container.outputData.XMLOUT.isSet(): # i.e. not import_merged
        with open(str(self.container.outputData.XMLOUT.fullPath), 'w') as f:
            f.write(newXml)
        self.container.outputData.XMLOUT.annotation = 'Pipeline XML'

        #  Write mmcif file of statistics from Aimless, not for import_merge
        self.makeCifStats(xmlroot)

      # Populate the performance indicator
      if haveaimless:
          try:
              eList = xmlroot.xpath('AIMLESS/ReflectionFile/SpacegroupName')
              #print('aimless_pipe.process_finish spacegroup',str(eList[0].text).strip())
              spGp = self.container.outputData.PERFORMANCE.spaceGroup
              if len(eList)>0: spGp.set(spGp.fix(str(eList[0].text).strip()))
          except:
              pass

          eList = xmlroot.xpath('AIMLESS/Result/Dataset/RmeasOverall/Overall')
          if len(eList)>0: self.container.outputData.PERFORMANCE.rMeas.set(float(str(eList[0].text).strip()))
          eList = xmlroot.xpath('AIMLESS/Result/Dataset/ResolutionHigh/Overall')
          if len(eList)>0: self.container.outputData.PERFORMANCE.highResLimit.set(float(str(eList[0].text).strip()))

      # Concatenate log files
      logs = ['job_1/log.txt','job_2/log.txt','job_3/log.txt','job_4/log.txt',
              'job_5/log.txt']
      if haveaimless and self.aimlesstwice:
          logs = logs + ['job_6/log.txt','job_7/log.txt']
      
      files = []
      for log in logs:
          fulllog = os.path.join(self.workDirectory,log)
          if os.path.isfile(fulllog):
              #print("Appending log ",log)
              files.append(fulllog)
      import fileinput
      outfile = os.path.join(self.workDirectory,'log.txt')
      fout = open(outfile, 'w')
      for line in fileinput.input(files):
          fout.write(line)

      # Emit finished signal with whatever status has been emitted 
      # by the last wrapper
      self.cleanup()
      
      if status == CPluginScript.FAILED:
          self.reportStatus(CPluginScript.UNSATISFACTORY)
      else:
          self.reportStatus(status)

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def buildCompleteMtz(self):
        """Recombine the primary observed dataset + FreeR into a tracked
        COMPLETE_MTZ in the pipeline job directory.

        Mirrors the reconstruction the legacy exportJobFile does, but produces
        a real tracked output (gleaned + purge-protected) rather than an
        on-demand file. Observed data first so it wins on any label clash.
        """
        obsPath = None
        if len(self.container.outputData.HKLOUT) > 0:
            candidate = str(self.container.outputData.HKLOUT[0].fullPath)
            if candidate and os.path.exists(candidate):
                obsPath = candidate
        if obsPath is None:
            return  # nothing observed to export

        sources = [obsPath]
        if self.container.outputData.FREEROUT.isSet():
            freerPath = str(self.container.outputData.FREEROUT.fullPath)
            if freerPath and os.path.exists(freerPath):
                sources.append(freerPath)

        completePath = os.path.join(self.workDirectory, 'COMPLETE_MTZ.mtz')
        from ccp4i2.lib.utils.jobs.export import combine_mtz_files
        combine_mtz_files(sources, completePath)
        self.container.outputData.COMPLETE_MTZ.setFullPath(completePath)
        self.container.outputData.COMPLETE_MTZ.annotation.set(
            'Complete reflection file (observed data + FreeR)')

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def makeMmcifXML(self, containerXML):
        if self.container.inputData.MMCIF_SELECTED_BLOCK.isSet():
            self.addElement(containerXML, 'mmcifblock',
                            str(self.container.inputData.MMCIF_SELECTED_BLOCK))
        if self.container.inputData.MMCIF_SELECTED_DETAILS.isSet():
            self.addElement(containerXML, 'mmcifblockdetails',
                            str(self.container.inputData.MMCIF_SELECTED_DETAILS))
        if self.container.inputData.MMCIF_SELECTED_INFO.isSet():
            self.addElement(containerXML, 'mmcifblockinfo',
                            str(self.container.inputData.MMCIF_SELECTED_INFO))
        if self.container.inputData.MMCIF_SELECTED_COLUMNS.isSet():
                self.addElement(containerXML, 'mmcifblockcolumns',
                                str(self.container.inputData.MMCIF_SELECTED_COLUMNS))

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def makeCifStats(self, aimlesspipexml):
        # Make mmcif-style statistics from Aimless_pipe XML

        # aimlesspipexml should contain a block AIMLESS_PIPE
        #   containing <AIMLESS> and <CTRUNCATE>
        filePath = os.path.join(self.workDirectory,'DataStatistics.cif')
        self.container.outputData.CIFSTATSOUT.setFullPath(filePath)
        self.container.outputData.CIFSTATSOUT.annotation = \
                                      'Statistics in mmcif format'
        outputfile = str(filePath)

        # Use 1st datasetname as blockname
        if getattr(self, "ndatasets", 1) == 1:
            blkname = self.container.inputData.UNMERGEDFILES[0].dataset
        else:
            blkname = self.container.inputData.UNMERGEDFILES[0].crystalName

        blockid = str(blkname)

        CifStatsExtractFromXML(aimlesspipexml, outputfile, blockid)

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def cleanup(self):
        # Clean up some files which are not always removed by
        # the PURGE mechanism
        print("*cleanup*")
        try:
            import glob
            wd = self.workDirectory
            filelist = glob.glob(wd+"/*/*.xmgr")
            for fn in filelist:
                os.remove(fn)
                # print(fn,"deleted")
            print("*cleanup done*")
        except:
            print("*cleanup failed*")

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def analyseResolution(self):
        # Run phaser_analysis to get resolution limit
        # infothreshold is limit on information content
        # Make self.phaser_analysis1xml XML element
        # Make self.autocutoffxml XML element
        # return anygood, flag for all datasets to maximum resolution
        # and maximum resolution
        print("analyseResolution")
        infothreshold = str(self.container.controlParameters.INFOCONTENTTHRESHOLD)

        self.phaser_analysis1xml = lxml_etree.Element('PHASER_ANALYSES')

        # start XML element for recording the results of the 1st Aimless 
        self.autocutoffxml = lxml_etree.Element('Autocutoff')
        
        # extract high resolution limits, allowing for multiple datasets
        datasetResultList =  self.aimless1xml.xpath('Result/Dataset')

        # We want to put into the autocutoffxml block information from both
        # Aimless and Phaser, so we need to match them here
        # If there are multiple datasets, then the Aimless XML has information
        # for each dataset, and there are multiple output files (identified
        # by Dname) which need to be processed  by phaser_analysis.
        # The entries in Aimless XML and the datasets in the list are
        # probably in the same order, but in case they are not,
        # we match the Dnames here
        
        # Extract information from Aimless xml for each dataset
        dsetinfo = {}
        for dataset in datasetResultList:
            pxdname = dataset.attrib['name']
            dname = pxdname.split('/')[2]
            inputresolution = \
                 dataset.find('ResolutionHigh/Overall').text.strip()
            estimates = dataset.xpath('ResolutionLimitEstimate[@type="CChalf"]')
            reslimit = 0.0
            for estimate in estimates:  # Pick out Overall limit
                direction = estimate.find('Direction').text
                if direction =='Overall':
                    reslimit = float(estimate.find('MaximumResolution').text)
                    message = ''
                    if estimate.find('Message') is not None:
                      message =  estimate.find('Message').text

            dsetinfo[dname] = {'pxdname': pxdname, 
                               'InputResolution': inputresolution,
                               'ResolutionEstimateCChalf': str(reslimit),
                               'Message': message}
        
        if len(dsetinfo) != self.ndatasets:
            print("!! Help dsetinfo wrong")
        
        maxres = 10000.0
        numalltomaxres = 0

        # Loop output datasets, run phaser_analysis for each one
        for filename in self.aimless.container.outputData.MTZMERGEDOUT:
            if self.ndatasets > 1:
                # Multiple datasets, extract Dname from filename to match dsetinfo
                #  filenames are "HKLOUT_dname.mtz"
                basename = str(filename).split('/')[-1]
                dname = basename.split('_')[1].split('.')[0]
            else:
                dname = list(dsetinfo.keys())[0]  # Key from sole dict entry
            pxdname = dsetinfo[dname]['pxdname']
            phaser_analysis = self.makePluginObject('phaser_analysis')
            phaser_analysis.container.inputData.HKLIN.set(filename)
            phaser_analysis.container.inputData.PXDNAME.set(pxdname)
            # Threshold
            phaser_analysis.container.controlParameters.copyData \
              (self.container.controlParameters, ['INFOCONTENTTHRESHOLD'])
            # Run phaser
            phaser_analysis.process()
            allOK, reslimit = phaser_analysis.getresolutionlimit()
            if allOK > 0:
                numalltomaxres += 1
                reslimit = float(dsetinfo[dname]['InputResolution'])
            maxres = min(maxres, reslimit)
            #print("***dname,reslimit,maxres",dname,reslimit,maxres)
            # Construct XML element dset for Autocutoff
            # <InputResolution>
            # <ResolutionEstimateCChalf>  limit found by CChalf metric
            # <ResolutionEstimate>  limit found by IC metric
            # <Message>  only if data go to maximum resolution
            # <InformationThreshold> information thresholdfor cutoff
            dset = lxml_etree.Element('Dataset')
            dset.set('name', pxdname)
            self.addElement(dset, 'InputResolution',
                            dsetinfo[dname]['InputResolution'])
            self.addElement(dset, 'ResolutionEstimateCChalf', 
                            dsetinfo[dname]['ResolutionEstimateCChalf'])
            self.addElement(dset, 'ResolutionEstimate',
                            "{:6.2f}".format(reslimit))
            message =  dsetinfo[dname]['Message']
            if message != '':
                self.addElement(dset, 'Message', message)
            self.autocutoffxml.append(dset)

            #  phaser_analysis XML
            phaseranalysisxml = phaser_analysis.getXML()
            # add InputResolution into Phaser XML since the file resolution
            # from Phaser is unreliable
            self.addResolutiontoPhaser(phaseranalysisxml,
                                       dsetinfo[dname]['InputResolution'])
            phaseranalysisxml.set('name', pxdname)
            self.phaser_analysis1xml.append(phaseranalysisxml)
                        
        # end loop datasets

        anygood = False
        cutoff = 'Yes'
        if numalltomaxres > 0:
            # at least one dataset goes to the maximum resolution
            #  so no need to run second Aimless
            anygood = True
            cutoff = 'No'
        self.addElement(self.autocutoffxml, 'Cutoff', cutoff)

        self.addElement(self.autocutoffxml, 'InformationThreshold', str(infothreshold))
        # Best resolution
        if maxres < 1000.0:
            self.addElement(self.autocutoffxml,
                            'ResolutionCutoff', "{:6.2f}".format(maxres))
        else:
            maxres = -1.0

        return anygood, maxres

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def analyseAgain(self):
        # Run phaser_analysis after final Aimless, if needed
        # infothreshold is limit on information content for analysis
        # Make self.phaser_analysisxml XML element

        if self.aimless1xml is None:
            # If Aimless is only run once
            self.aimless1xml = CCP4Utils.openFileToEtree(self.aimless.makeFileName( 'PROGRAMXML' ) )

        datasetResultList =  self.aimless1xml.xpath('Result/Dataset')
        dnames = []
        pxdnames = {}
        inputresolutions = {}
        for dataset in datasetResultList:
            pxdname = dataset.attrib['name']
            dname = pxdname.split('/')[2]
            dnames.append(dname)
            pxdnames[dname] = pxdname
            inputresolutions[dname] = dataset.find('ResolutionHigh/Overall').text.strip()

        # This will contain a PHASER_ANALYSIS block for each dataset
        self.phaser_analysisxml = lxml_etree.Element('PHASER_ANALYSES')

        # Loop output datasets, run phaser_analysis for each one
        for filename in self.aimless.container.outputData.MTZMERGEDOUT:
            if self.ndatasets > 1:
                # Multiple datasets, extract Dname from filename to match dsetinfo
                #  filenames are "HKLOUT_dname.mtz", dname may contain "_"
                basename = str(filename).split('/')[-1]
                i = basename.find('_')
                if i < 0: i = 0
                j = min(i+1,len(basename)-1)
                dname = basename[j:].split('.')[0]
            else:
                dname = dnames[0]
            pxdname = pxdnames[dname]
        
            phaser_analysis = self.makePluginObject('phaser_analysis')
            phaser_analysis.container.inputData.HKLIN.set(filename)
            phaser_analysis.container.inputData.PXDNAME.set(pxdname)
            sys.stdout.flush()
        
            # Threshold
            phaser_analysis.container.controlParameters.copyData(self.container.controlParameters, ['INFOCONTENTTHRESHOLD'])
            rstatus = phaser_analysis.process()
            print("after Phaser, status", rstatus, CPluginScript.FAILED)
            if rstatus  == CPluginScript.FAILED:
                message = phaser_analysis.resultObject.ErrorMessage()
                phaserelement = lxml_etree.Element('PHASER_ANALYSIS')
                phaserfailXML = lxml_etree.SubElement(phaserelement,'PhaserFailMessage')
                phaserfailXML.text = message
                self.phaser_analysisxml.append(phaserelement)
                return
            
            allOK, reslimit = phaser_analysis.getresolutionlimit()

            #  phaser_analysis XML
            phaseranalysisxml = phaser_analysis.getXML()
            # add InputResolution into Phaser XML since the file resolution
            # from Phaser is unreliable
            self.addResolutiontoPhaser(phaseranalysisxml, inputresolutions[dname])
            phaseranalysisxml.set('name', pxdname)
            self.phaser_analysisxml.append(phaseranalysisxml)
        # end loop datasets

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
    def addResolutiontoPhaser(self, xmlblock, inputresolution):
        # add InputResolution into Phaser XML since the file resolution
        # from Phaser is unreliable
        res = xmlblock.find('Analysis/Resolution')
        self.addElement(res,'InputResolution', inputresolution),

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
    def checkaimlessresult(self, xmlnode):
        # Returns None if OK, else error message
        # Other wise add error message to xmlnode

        message = None
        result = xmlnode.xpath("Result")
        datasets = result[0].xpath("Dataset")
        if len(datasets) == 0:
            print("no datasets")
            return message

        # Limits for inner shell statistics
        cchalfdisaster = self.container.controlParameters.CCHALFDISASTER
        multiplicitydisaster = \
                   self.container.controlParameters.MULTIPLICITYDISASTER
        
        OK = True
        innercchalf = "0.000"
        multiplicity = "0.0"
        for dataset in datasets:
            # Get statistics for inner shell
            innercchalf = dataset.xpath("CChalf/Inner")[0].text

            #  Check that there enough data, get multiplicity
            multiplicity = dataset.xpath("Multiplicity/Inner")[0].text

            # Test against disaster limits
            #    Disaster if CC(1/2) very low in inner shell,
            #    and reasonable multiplicity
            #    but allow CChalf == 0.000
            if  (not '0.000' in innercchalf) and \
               (float(innercchalf) < float(cchalfdisaster)):
                # fails CC(1/2) test
                if float(multiplicity) > float(multiplicitydisaster):
                    # ... and good multiplicity
                    OK = False

        if OK:
            return message  # no problem

        #  Bail out if Aimless has reported that the data are really poor
        message = "SERIOUS PROBLEM: the data are VERY poor"
        message += ", as identified"+\
                  " by poor statistics in the inner resolution shell"
        message += " CC(1/2) = "+str(innercchalf)+", less than threshold "+\
                   str(cchalfdisaster)
        message += ", with sufficient multiplicity of "+str(multiplicity)+\
                   ", greater than threshold "+str(multiplicitydisaster)
        
        return message


    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def addElement(self, containerXML, elementname, elementtext):
        e2 = lxml_etree.Element(elementname)
        e2.text = elementtext
        containerXML.append(e2)

    # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
    def _configureFreerflag(self, plugin, complete):
      """Set up the freerflag wrapper from this pipeline's data and control
      parameters. Returns the FreeR output path. Pure configuration, so it
      can be checked without CCP4."""
      plugin.container.inputData.F_SIGF = self.container.outputData.HKLOUT[0]
      plugin.container.inputData.FREERFLAG = self.container.inputData.FREERFLAG
      plugin.container.controlParameters.COMPLETE = self.container.controlParameters.COMPLETE
      plugin.container.controlParameters.FRAC = \
                          self.container.controlParameters.FREER_FRACTION
      plugin.container.controlParameters.CUTRESOLUTION = \
                          self.container.controlParameters.CUTRESOLUTION
      filePath = os.path.join(self.workDirectory,'FREERFLAG.mtz')
      plugin.container.outputData.FREEROUT.setFullPath(filePath)
      # Set optional COMPLETE flag: GEN_MODE = 'GEN_NEW' or 'COMPLETE'
      plugin.container.controlParameters.GEN_MODE.set('COMPLETE' if complete else 'GEN_NEW')
      # The pipeline's cell-difference override covers BOTH cell gates: the
      # CellCheck above (skipped by the caller when set) and the wrapper's
      # index-only join of data with the input FreeR set.
      if self.container.controlParameters.OVERRIDE_CELL_DIFFERENCE:
          plugin.container.controlParameters.OVERRIDE_CELL_DIFFERENCE.set(True)
      return filePath

    def runFreerflag(self):
      print("runFreerflag")

      complete = False
      if self.container.inputData.FREERFLAG.isSet():
          # Check for cell compatibility with input FreeR set
          # Extending existing FreeR
          tolerance = None # use default
          cellcheck = \
             CellCheck(self.container.outputData.HKLOUT[0].fileContent,
                       self.container.inputData.FREERFLAG.fileContent,
                       tolerance)
          cellsAreTheSame, freerReportXML = cellcheck.checks()
          
          complete = True
          if (not self.container.controlParameters.OVERRIDE_CELL_DIFFERENCE) and \
                 (not cellsAreTheSame['validity']):
              # Not compatible
              status = CPluginScript.FAILED
              print('Cells not compatible', status)
              return status, freerReportXML

      freerReportXML = None
      self.freerflag = self.makePluginObject('freerflag')
      filePath = self._configureFreerflag(self.freerflag, complete)

      if not complete:
          # Generating new FreeR
          # Fraction for FreeR if specified
          if self.container.controlParameters.FREER_FRACTION.isSet():
              frac = self.container.controlParameters.FREER_FRACTION
              # print("FreeR fraction", type(frac), frac)
              freerReportXML = lxml_etree.Element('FreeRfraction')
              freerReportXML.text = frac.__str__()

      # Run the FreeR wrapper
      status = self.freerflag.process()
      if status == CPluginScript.SUCCEEDED:
        self.container.outputData.FREEROUT.setFullPath(filePath)
        # print "FREEROUT",self.container.outputData.FREEROUT.fileContent
        if self.container.outputData.FREEROUT.fileContent.spaceGroup.isSet():
            sgname = self.container.outputData.FREEROUT.fileContent.spaceGroup.__str__()
        else:
            sgname = 'Unk'

        title = "New Freer;"
        if complete:
            title = 'Extended freeR;'

        highresFRformatted = "%7.2f" % float(self.container.outputData.FREEROUT.fileContent.resolutionRange.high)
        title += ' Spg:'+str(sgname).strip()+';Resln:'+highresFRformatted.strip() + "A;"
        try:
          title = title + "Cell:"+self.container.outputData.FREEROUT.fileContent.cell.guiLabel()
        except Exception as e:
          print('Error writing cell parameters',e)

        #print("Title:",title)
        self.container.outputData.FREEROUT.annotation.set(title)
      else:
        nMergeFail = self.freerflag.getErrorReport().count(cls=CPluginScript,code=32)
        # print("nMergeFail", nMergeFail)
        if nMergeFail>0: return 100, freerReportXML
          
      return status, freerReportXML


# ----------------------------------------------------------------------
# Function to return list of names of exportable MTZ(s)
def exportJobFile(jobId=None,mode=None):
    from ccp4i2.core import CCP4Modules

    jobDir = CCP4Modules.PROJECTSMANAGER().jobDirectory(jobId=jobId,create=False)
    exportFile = os.path.join(jobDir,'exportMtz.mtz')
    if os.path.exists(exportFile): return exportFile

    childJobs = CCP4Modules.PROJECTSMANAGER().db().getChildJobs(jobId=jobId,details=True)
    #print 'aimless.exportMtz',childJobs
    truncateOut = None
    freerflagOut = None
    for jobNo,subJobId,taskName  in childJobs:
      if taskName == 'ctruncate':
        truncateOut = os.path.join( CCP4Modules.PROJECTSMANAGER().jobDirectory(jobId=subJobId,create=False),'HKLOUT.mtz')
        if not os.path.exists(truncateOut): truncateOut = None
      elif taskName == 'freerflag':
        freerflagOut = os.path.join( CCP4Modules.PROJECTSMANAGER().jobDirectory(jobId=jobId,create=False),'FREERFLAG.mtz')
        if not os.path.exists(freerflagOut): freerflagOut = None
    if truncateOut is None: return None
    if freerflagOut is None: return truncateOut

    # Combine the ctruncate observed data with the FreeR column into one MTZ.
    # gemmi-based (no cad binary); observed data first so it wins on conflict.
    from ccp4i2.lib.utils.jobs.export import combine_mtz_files
    try:
        return str(combine_mtz_files([truncateOut, freerflagOut], exportFile))
    except Exception as e:
        print('ERROR: aimless_pipe.exportJobFile combine failed:', e)
        return None
 
def exportJobFileMenu(jobId=None):
    # Return a list of items to appear on the 'Export' menu - each has three subitems:
    # [ unique identifier - will be mode argument to exportJobFile() , menu item , mime type (see CCP4CustomMimeTypes module) ]
    return [ [ 'complete_mtz' ,'MTZ file' , 'application/CCP4-mtz' ] ]
