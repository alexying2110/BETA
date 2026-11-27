"""HTML report strings of the motif analysis, copied verbatim from the original
``Motif_Scan.out2html`` (line continuations and whitespace included, so the report is byte-identical)."""
# flake8: noqa
TEMPLATE = '<!DOCTYPE html PUBLIC "-//W3C//DTD XHTML 1.0 Strict//EN" "http://www.w3.org/TR/xhtml1/DTD/xhtml1-strict.dtd">\n\
                    <html xmlns="http://www.w3.org/1999/xhtml" xml:lang="en" lang="en">\n\
                        <head>\n\
                            <meta http-equiv="Content-Type" content="text/html; charset=utf-8" />\n\
                            <title>BETA Motif Part</title>\n \
                            <link rel="stylesheet" type="text/css" href="styles.css" />\n\
                        </head>\n\
                        <body>\n\
                            <div class="section" id="page"> <!-- Defining the #page section with the section tag -->\n\
                                <div class="header"> <!-- Defining the header section of the page with the appropriate tag -->\n\
                                    <h1>BETA: Motif Analysis</h1>\n\
                                    <h3>Motif Scan on the TF Target Genes</h3>\n\
                                </div>\n\
                                <div class="section" id="articles"> <!-- A new section with the articles -->\n\
                                    <div class="line"></div>  <!-- Dividing line -->\n\
                                    <div class="article" id="article1"> <!-- The new article tag. The id is supplied so it can be scrolled into view. -->\n\
                                        <h2>Part1: Up Target Genes</h2>\n\
                                        <div class="line"></div>\n\
                                        <div class="articleBody clear">\n\
                                            <table style="text-align: left; width: 100%%" cellpadding="2" cellspacing="2" border="1" style="border: 1px solid #000;" >\n\
                                                %s\n\
                                                %s\n\
                                            </table>\n\
                                       </div>\n\
                                    </div>\n\
                                    <div class="line"></div>\n\
                                    <div class="article" id="article2">\n\
                                        <h2>Part2: Down Target Genes</h2>\n\
                                        <div class="line"></div>\n\
                                        <div class="articleBody clear">\n\
                                           <table style="text-align: left; width: 100%%" cellpadding="2" cellspacing="2" border="1" style="border: 1px solid #000;" >\n\
                                                %s\n\
                                                %s\n\
                                           </table>\n\
                                        </div>\n\
                                    </div>\n\
                                    <div class="line"></div>\n\
                                    <div class="article" id="article3">\n\
                                        <h2>Part3: UP vs DOWN Motif Scan</h2>\n\
                                        <div class="line"></div>\n\
                                        <div class="articleBody clear">\n\
                                           <table style="text-align: left; width: 100%%" cellpadding="2" cellspacing="2" border="1" style="border: 1px solid #000;" >\n\
                                                %s\n\
                                                %s\n\
                                           </table>\n\
                                        </div>\n\
                                    </div>\n\
                                    <div class="line"></div>  <!-- Dividing line -->\n\
                                    <div class="article" id="article1"> <!-- The new article tag. The id is supplied so it can be scrolled into view. -->\n\
                                        <h2>Part4: Up VS Non Target Motif</h2>\n\
                                        <div class="line"></div>\n\
                                        <div class="articleBody clear">\n\
                                            <table style="text-align: left; width: 100%%" cellpadding="2" cellspacing="2" border="1" style="border: 1px solid #000;" >\n\
                                                %s\n\
                                                %s\n\
                                            </table>\n\
                                       </div>\n\
                                    </div>\n\
                                    <div class="line"></div>  <!-- Dividing line -->\n\
                                    <div class="article" id="article1"> <!-- The new article tag. The id is supplied so it can be scrolled into view. -->\n\
                                        <h2>Part5: Down VS Non Target Motif</h2>\n\
                                        <div class="line"></div>\n\
                                        <div class="articleBody clear">\n\
                                            <table style="text-align: left; width: 100%%" cellpadding="2" cellspacing="2" border="1" style="border: 1px solid #000;" >\n\
                                                %s\n\
                                                %s\n\
                                            </table>\n\
                                       </div>\n\
                                    </div>\n\
                                </div>\n\
                                <div class="footer"> <!-- Marking the footer section -->\n\
                                   <div class="line"></div>\n\
                                       <p>BETA: Binding and Expression Target Analysis</p> <!-- Change the copyright notice -->\n\
                                       <a href="#" class="up">Go UP</a>\n\
                               </div>\n\
                            </div> <!-- Closing the #page section -->\n\
                        <script type="text/javascript" src="http://ajax.googleapis.com/ajax/libs/jquery/1.3.2/jquery.min.js"></script>\n\
                        <script type="text/javascript" src="jquery.scrollTo-1.4.2/jquery.scrollTo-min.js"></script>\n\
                        <script type="text/javascript" src="script.js"></script>\n\
                        </body>\n\
                    </html>'
TABLETITLE = '\n\
                                    <tr>\n\
                                        <th>\n\
                                            <font size="4" color="yellow">Symbol</font>\n\
                                        </th>\n\
                                        <th>\n\
                                            <font size="4" color="yellow">DNA BindDom</font>\n\
                                        </th>\n\
                                        <th>\n\
                                            <font size="4" color="yellow">Species</font>\n\
                                        </th>\n\
                                        <th>\n\
                                            <font size="4" color="yellow">Pvalue (T Test)</font>\n\
                                        </th>\n\
                                        <th>\n\
                                            <font size="4" color="yellow">T Score</font>\n\
                                        </th>\n\
                                        <th>\n\
                                            <font size="4" color="yellow">Logo</font>\n\
                                        </th>\n\
                                     </tr>'
NONTABLE = '<p></p>'
SUBTEMPLATE = '\n\
                                    <tr>\n\
                                        <td>\n\
                                            %s\n\
                                        </td>\n\
                                        <td>\n\
                                            %s\n\
                                        </td>\n\
                                        <td>\n\
                                            <font size="4" >%s</font>\n\
                                        </td>\n\
                                        <td>\n\
                                            <font size="4" >%s</font>\n\
                                        </td>\n\
                                        <td>\n\
                                            <font size="4" >%s</font>\n\
                                        </td>\n\
                                        <td>\n\
                                            <img width="500" height="220" border="0" align="left" alt="some_text" src=%s>\n\
                                        </td>\n\
                                    </tr>'
CLUSTER = '\n                                        <p><font size="4">%s</font></p>\n'
