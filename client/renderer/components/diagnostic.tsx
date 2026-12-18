import React, { useState, useMemo } from "react";
import {
  Card,
  CardHeader,
  CardContent,
  Collapse,
  Typography,
  Box,
  IconButton,
  Accordion,
  AccordionSummary,
  AccordionDetails,
  Alert,
  Chip,
  Button,
  Dialog,
  DialogActions,
  DialogContent,
  TextField,
} from "@mui/material";
import { alpha, Theme } from "@mui/material/styles";
import {
  ExpandMore as ExpandMoreIcon,
  Error as ErrorIcon,
  Warning as WarningIcon,
  Info as InfoIcon,
  KeyboardArrowDown as KeyboardArrowDownIcon,
  KeyboardArrowRight as KeyboardArrowRightIcon,
  ContentCopy as ContentCopyIcon,
  Check as CheckIcon,
  MailOutline as MailOutlineIcon,
} from "@mui/icons-material";
import {
  ErrorReport,
  HeaderInfo,
  describeReport,
  parseDiagnosticXml,
} from "../lib/diagnostic-parse";
import {
  REPORT_EMAIL,
  fetchJobLogTails,
  fetchServerEnvironment,
  formatErrorReport,
  reportMailto,
} from "../lib/error-report";
import { darkCustomColors, lightCustomColors } from "../theme/palette";
import { DialogTitleWithClose } from "./dialog-title-with-close";

/**
 * Surface colours for the diagnostic panel, resolved against the active theme.
 *
 * Every colour here has to be derived from the theme rather than named as a
 * fixed palette shade: `grey.100` behind `text.primary` is dark-on-light in
 * light mode and white-on-light in dark mode (the reported bug), and MUI's
 * `error.light` is a saturated red that swallows white text. The error rows
 * are therefore tinted with a translucent `error.main` over whatever the paper
 * colour is, and the preformatted blocks take the palette's own mode-aware
 * grey pair with the text colour stated explicitly.
 */
export function diagnosticSurfaceColors(theme: Theme) {
  const dark = theme.palette.mode === "dark";
  const ui = (dark ? darkCustomColors : lightCustomColors).ui;
  const error = theme.palette.error.main;
  return {
    /** Details and stack-trace <pre> blocks. */
    pre: {
      backgroundColor: ui.veryLightGray,
      color: theme.palette.text.primary,
    },
    /** AccordionSummary of an ERROR report: collapsed, expanded, hovered. */
    errorSummary: {
      idle: alpha(error, dark ? 0.16 : 0.08),
      expanded: alpha(error, dark ? 0.28 : 0.16),
      hover: alpha(error, dark ? 0.32 : 0.2),
    },
  };
}

interface DiagnosticProps {
  xmlDocument: string;
  /**
   * Rendered inside a report rather than as the Diagnostics tab.
   *
   * The tab fills the viewport and scrolls itself; a failure panel embedded in
   * a report is one section among several and must scroll with the page, or it
   * puts a fixed-height scroll box in the middle of the report.
   */
  embedded?: boolean;
  /**
   * The job these errors belong to. When given, the report a user copies or
   * emails ends with the tails of the job's logs (and of its failed steps').
   */
  jobId?: number;
}

const Diagnostic: React.FC<DiagnosticProps> = ({ xmlDocument, embedded, jobId }) => {
  const [expandedCard, setExpandedCard] = useState<number>(-1); // Initially nothing expanded
  const [expandedStacks, setExpandedStacks] = useState<Set<number>>(new Set()); // Track which stack traces are open

  const { header, errorReports } = useMemo(
    () => parseDiagnosticXml(xmlDocument),
    [xmlDocument]
  );

  // Auto-expand the first ERROR on mount
  React.useEffect(() => {
    const firstErrorIndex = errorReports.findIndex(
      (report) => report.severity.toUpperCase() === "ERROR"
    );
    if (firstErrorIndex !== -1) {
      setExpandedCard(firstErrorIndex);
    }
  }, [errorReports]);

  const getSeverityIcon = (severity: string) => {
    switch (severity.toUpperCase()) {
      case "ERROR":
        return <ErrorIcon color="error" />;
      case "WARNING":
        return <WarningIcon color="warning" />;
      default:
        return <InfoIcon color="info" />;
    }
  };

  const getSeverityColor = (severity: string): "error" | "warning" | "info" => {
    switch (severity.toUpperCase()) {
      case "ERROR":
        return "error";
      case "WARNING":
        return "warning";
      default:
        return "info";
    }
  };

  // The whole report as text, with versions and platform, for the user to
  // send on. When the clipboard is refused the text opens in a dialog to be
  // selected by hand instead.
  const [copied, setCopied] = useState(false);
  const [reportText, setReportText] = useState<string | null>(null);
  // "Report by email" always shows the text (the user sees exactly what they
  // are about to send) and says whether it reached the clipboard.
  const [emailing, setEmailing] = useState(false);
  const [emailCopied, setEmailCopied] = useState(false);
  const buildReport = async () => {
    const [server, logTails] = await Promise.all([
      fetchServerEnvironment(),
      jobId === undefined ? Promise.resolve(null) : fetchJobLogTails(jobId),
    ]);
    return formatErrorReport(header, errorReports, server, navigator.userAgent, logTails);
  };
  const copyText = async (text: string) => {
    try {
      await navigator.clipboard.writeText(text);
      return true;
    } catch {
      return false;
    }
  };
  const handleCopyReport = async () => {
    const text = await buildReport();
    if (await copyText(text)) {
      setCopied(true);
      setTimeout(() => setCopied(false), 2000);
    } else {
      setEmailing(false);
      setReportText(text);
    }
  };
  const handleEmailReport = async () => {
    const text = await buildReport();
    setEmailCopied(await copyText(text));
    setEmailing(true);
    setReportText(text);
  };
  const closeReport = () => {
    setReportText(null);
    setEmailing(false);
  };

  const handleCardToggle = (index: number) => {
    setExpandedCard(expandedCard === index ? -1 : index);
  };

  const handleStackToggle = (index: number) => {
    setExpandedStacks((prev) => {
      const newSet = new Set(prev);
      if (newSet.has(index)) {
        newSet.delete(index);
      } else {
        newSet.add(index);
      }
      return newSet;
    });
  };

  if (!errorReports.length) {
    return (
      <Box
        sx={{
          ...(embedded ? {} : { height: "calc(100vh - 19rem)", overflowY: "auto" }),
          p: 2,
        }}
      >
        <Alert severity="info">
          No error reports found in the diagnostic data.
        </Alert>
      </Box>
    );
  }

  return (
    <Box
      sx={{
        ...(embedded ? {} : { height: "calc(100vh - 21rem)", overflowY: "auto" }),
        width: "100%",
        p: 2,
      }}
    >
      {/* Header Information */}
      {header.pluginName && (
        <Card sx={{ mb: 2 }}>
          <CardHeader
            title="Job Information"
            slotProps={{ title: { typography: { variant: "h6" } } }}
          />
          <CardContent>
            <Box
              sx={{
                display: "grid",
                gridTemplateColumns: "repeat(auto-fit, minmax(200px, 1fr))",
                gap: 1,
              }}
            >
              {header.pluginName && (
                <Typography variant="body2">
                  <strong>Plugin:</strong> {header.pluginName}
                </Typography>
              )}
              {header.projectName && (
                <Typography variant="body2">
                  <strong>Project:</strong> {header.projectName}
                </Typography>
              )}
              {header.jobNumber && (
                <Typography variant="body2">
                  <strong>Job #:</strong> {header.jobNumber}
                </Typography>
              )}
              {header.creationTime && (
                <Typography variant="body2">
                  <strong>Created:</strong> {header.creationTime}
                </Typography>
              )}
              {header.userId && (
                <Typography variant="body2">
                  <strong>User:</strong> {header.userId}
                </Typography>
              )}
              {header.hostName && (
                <Typography variant="body2">
                  <strong>Host:</strong> {header.hostName}
                </Typography>
              )}
            </Box>
          </CardContent>
        </Card>
      )}

      {/* Error Reports */}
      <Box sx={{ display: "flex", alignItems: "center", gap: 1, mb: 1 }}>
        <Typography variant="h6" sx={{ flexGrow: 1 }}>
          Error Reports ({errorReports.length})
        </Typography>
        <Button
          size="small"
          variant="outlined"
          onClick={handleCopyReport}
          startIcon={copied ? <CheckIcon color="success" /> : <ContentCopyIcon />}
        >
          {copied ? "Copied" : "Copy error report"}
        </Button>
        <Button
          size="small"
          variant="outlined"
          onClick={handleEmailReport}
          startIcon={<MailOutlineIcon />}
        >
          Report by email
        </Button>
      </Box>
      <Dialog
        open={reportText !== null}
        onClose={closeReport}
        maxWidth="md"
        fullWidth
      >
        <DialogTitleWithClose onClose={closeReport}>
          {emailing ? "Report this problem to CCP4" : "Error report"}
        </DialogTitleWithClose>
        <DialogContent>
          {emailing && (
            <Alert severity="info" sx={{ mb: 2 }}>
              {emailCopied
                ? "The report below has been copied. "
                : "Select and copy the report below. "}
              Paste it into an email to <strong>{REPORT_EMAIL}</strong>, with a
              line about what you were doing. It holds the versions, the
              recorded errors and the ends of the job&apos;s log files, which
              can include file paths; no data files are included, and nothing
              is sent until you send the email.
            </Alert>
          )}
          <TextField
            value={reportText ?? ""}
            multiline
            fullWidth
            minRows={12}
            maxRows={24}
            slotProps={{
              input: {
                readOnly: true,
                sx: { fontFamily: "monospace", fontSize: "0.75rem" },
              },
            }}
            onFocus={(event) => event.target.select()}
          />
        </DialogContent>
        {emailing && (
          <DialogActions>
            <Button
              onClick={async () => setEmailCopied(await copyText(reportText ?? ""))}
              startIcon={<ContentCopyIcon />}
            >
              Copy again
            </Button>
            {/* An anchor, not window.open: the desktop app turns window.open
                into a new app window, while a mailto: link is handed to the
                system's mail program. */}
            <Button
              component="a"
              href={reportMailto(header)}
              variant="contained"
              startIcon={<MailOutlineIcon />}
            >
              Open an email to {REPORT_EMAIL}
            </Button>
          </DialogActions>
        )}
      </Dialog>

      {errorReports.map((report, index) => {
        const isError = report.severity.toUpperCase() === "ERROR";
        return (
          <Accordion
            key={index}
            expanded={expandedCard === index}
            onChange={() => handleCardToggle(index)}
            sx={{
              mb: 1,
              ...(isError && {
                border: "1px solid",
                borderColor: "error.main",
                borderLeft: "4px solid",
                borderLeftColor: "error.main",
              }),
            }}
          >
            <AccordionSummary
              expandIcon={<ExpandMoreIcon />}
              sx={(theme) => {
                const { errorSummary } = diagnosticSurfaceColors(theme);
                const expanded = expandedCard === index;
                return {
                  backgroundColor: isError
                    ? expanded
                      ? errorSummary.expanded
                      : errorSummary.idle
                    : expanded
                    ? theme.palette.action.selected
                    : theme.palette.background.paper,
                  "&:hover": {
                    backgroundColor: isError
                      ? errorSummary.hover
                      : theme.palette.action.hover,
                  },
                };
              }}
            >
            <Box
              sx={{
                display: "flex",
                alignItems: "center",
                gap: 1,
                width: "100%",
              }}
            >
              {getSeverityIcon(report.severity)}
              <Typography variant="h6" component="div" sx={{ flexGrow: 1 }}>
                {describeReport(report)}
              </Typography>
              <Chip
                label={report.severity}
                color={getSeverityColor(report.severity)}
                size="small"
              />
            </Box>
          </AccordionSummary>
          <AccordionDetails>
            <Box sx={{ display: "flex", flexDirection: "column", gap: 2 }}>
              {/* Description -- absent for most reports, so do not draw an
                  empty heading over nothing. */}
              {report.description && (
                <Box>
                  <Typography
                    variant="subtitle2"
                    color="text.secondary"
                    gutterBottom
                  >
                    Description
                  </Typography>
                  <Typography variant="body2">{report.description}</Typography>
                </Box>
              )}

              {/* Details */}
              {report.details && (
                <Box>
                  <Typography
                    variant="subtitle2"
                    color="text.secondary"
                    gutterBottom
                  >
                    Details
                  </Typography>
                  <Box
                    component="pre"
                    sx={(theme) => ({
                      ...diagnosticSurfaceColors(theme).pre,
                      p: 2,
                      borderRadius: 1,
                      fontSize: "0.875rem",
                      fontFamily: "monospace",
                      whiteSpace: "pre-wrap",
                      wordBreak: "break-word",
                      maxHeight: "200px",
                      overflow: "auto",
                    })}
                  >
                    {report.details}
                  </Box>
                </Box>
              )}

              {/* Stack Trace - Now Collapsible */}
              {report.stack && (
                <Box>
                  <Button
                    onClick={() => handleStackToggle(index)}
                    startIcon={
                      expandedStacks.has(index) ? (
                        <KeyboardArrowDownIcon />
                      ) : (
                        <KeyboardArrowRightIcon />
                      )
                    }
                    sx={{
                      justifyContent: "flex-start",
                      p: 0,
                      minWidth: "auto",
                      textTransform: "none",
                      color: "text.secondary",
                      "&:hover": {
                        backgroundColor: "transparent",
                        color: "primary.main",
                      },
                    }}
                  >
                    <Typography variant="subtitle2">Stack Trace</Typography>
                  </Button>
                  <Collapse in={expandedStacks.has(index)}>
                    <Box
                      component="pre"
                      sx={(theme) => ({
                        ...diagnosticSurfaceColors(theme).pre,
                        p: 2,
                        borderRadius: 1,
                        fontSize: "0.75rem",
                        fontFamily: "monospace",
                        whiteSpace: "pre-wrap",
                        wordBreak: "break-word",
                        maxHeight: "300px",
                        overflow: "auto",
                        mt: 1,
                      })}
                    >
                      {report.stack}
                    </Box>
                  </Collapse>
                </Box>
              )}
            </Box>
          </AccordionDetails>
        </Accordion>
        );
      })}
    </Box>
  );
};

export default Diagnostic;
